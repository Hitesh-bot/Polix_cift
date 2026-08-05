#!/usr/bin/env python3
# Script to fetch GCN notices between two dates and save to CSV
# Usage: python fetch_gcn_notices.py --start 2024-01-01T10:00:00 --end 2024-01-05T10:00:00 --output notices.csv

import requests
import queue
from threading import Thread
import threading
import argparse
import re
from datetime import datetime, timezone, timedelta, time
import csv
from typing import List, Tuple, Dict, Any
import time
from bs4 import BeautifulSoup as bs
from astropy.time import Time, TimeDelta
from astropy import units as u
from astropy.coordinates import SkyCoord, get_sun
import pandas as pd
import os

# Queue for thread-safe processing
q = queue.Queue()
lock = threading.Lock()
all_notices = []  # Store all found notices

# Base URL for GCN notices
BASE_URL = "https://gcn.gsfc.nasa.gov/"

# List of mission pages to check
links = [
    'konus_grbs.html', 
    'integral_grbs.html', 
    'integral_spiacs.html', 
    'swift_grbs.html', 
    'agile_mcal.html', 
    'fermi_grbs.html', 
    'fermi_gbm_subthresh_archive.html', 
    'maxi_grbs.html', 
    'calet_triggers.html', 
    'gecam_events.html', 
    'lvc_events.html',
    'ipn/gcn_ipn_raw.html',
]   #ipn

def isot_to_astrosat(time):
	time0 = '2010-01-01T00:00:00'
	t0 = Time(time0,format='isot',scale='utc')
	t = Time(time,format='isot',scale='utc')
	dt = t - t0
	return dt.sec

def parse_mission_notices(rel_link: str, start_time: Time, end_time: Time) -> List[Dict[str, Any]]:
    """
    Parse all notices from a specific mission page between start and end time
    
    Args:
        rel_link: The relative link to the mission's GCN page
        start_time: Start time to filter notices
        end_time: End time to filter notices
    
    Returns:
        List of dictionaries containing notice information in the X-ray and gamma-ray bands.
    """
    mission_name = rel_link.replace('.html', '').replace('_', ' ').upper()
    notices = []
    
    try:
        r = requests.get(f"{BASE_URL}{rel_link}")
        if r.status_code != 200:
            print(f"\033[91mFailed to retrieve data from {rel_link}: Status code {r.status_code}\033[0m")
            return notices
    except ConnectionError:
        print(f"\033[91mConnection error when accessing {rel_link}. Retrying in 10 seconds\033[0m")
        time.sleep(10)
        return parse_mission_notices(rel_link, start_time, end_time)
    except Exception as e:
        print(f"\033[91mError accessing {rel_link}: {str(e)}\033[0m")
        return notices
    
    # Parse the HTML content
    soup = bs(r.content, "html.parser")
    
    try:
        # Find the main table
        tables = soup.findAll('table')
        if not tables:
            print(f"\033[93mNo tables found in {rel_link}\033[0m")
            return notices
        
        table = tables[0]
        list_of_records = table.findAll('tr')
        
        # Skip header rows
        if re.match('.*(Trigger|Event|Observation|Transient).*', list_of_records[0].find('th').text, re.IGNORECASE):
            list_of_records = list_of_records[1:]
        
        if list_of_records and list_of_records[0].find('th') and list_of_records[0].find('th').text.strip() == "":
            list_of_records = list_of_records[1:]
        
        # If no data rows remain
        if not list_of_records:
            return notices
        
        # Find column indices
        table_header = list_of_records[0].findAll('th')
        date_idx = time_idx = ra_idx = dec_idx = trigger_idx = error_idx = -1
        
        for idx, header in enumerate(table_header):
            header_text = header.text.strip().lower()
            if 'date' in header_text:
                date_idx = idx
            if 'time' in header_text:
                time_idx = idx
            if 'ra' in header_text:
                ra_idx = idx
            if 'dec' in header_text:
                dec_idx = idx
            if 'error' in header_text:
                error_idx = idx
            if any(term in header_text for term in ['trig', 'id', 'name', 'eventnum']):
                trigger_idx = idx
        
        if date_idx < 0 or time_idx < 0:
            print(f"\033[93mCould not find date or time column in {rel_link}\033[0m")
            return notices
        
        # Process data rows
        for row in list_of_records[1:]:
            cells = row.findAll('td')
            if len(cells) <= max(date_idx, time_idx):
                continue  # Skip incomplete rows
            
            # Extract date and time
            date_str = cells[date_idx].text.strip()
            time_str = cells[time_idx].text.strip()
            
            # Clean time string
            time_str = re.match("([^\.UT]*)", time_str).group(0) if re.match("([^\.UT]*)", time_str) else time_str
            
            # Create ISO datetime string
            datetime_str = f"{date_str}T{time_str}"
            
            # Parse the time in various formats
            event_time = None
            for fmt in ["%y/%m/%dT%H:%M:%S", "%Y%m%dT%H:%M:%S", "%Y/%m/%dT%H:%M:%S"]:
                try:
                    event_time = Time.strptime(datetime_str, fmt)
                    break
                except ValueError:
                    continue
            
            if event_time is None:
                continue  # Skip if time couldn't be parsed
            
            if mission_name == "LVC EVENTS":
                nature = "LVKN"
            else:
                nature = "GRBN"
            
            # Check if the event is within our time range
            if start_time <= event_time <= end_time:
                # Extract other information
                notice_data = {
                    "mission": mission_name.lower(),
                    "time": event_time.isot,
                    "Nature": nature,
                    "channel_name": None,  # Channel name not available in current data
                    "ra": None,
                    "dec": None,
                    "trigger_id": None,
                    "url": "",
                    "error":None,
                    "astrosat_time": round(isot_to_astrosat(event_time.isot),1)
                }
                
                # Extract RA and Dec if available
                if ra_idx >= 0 and ra_idx < len(cells) and dec_idx >= 0 and dec_idx < len(cells):
                    try:
                        ra_val = float(cells[ra_idx].text.strip())
                        dec_val = float(cells[dec_idx].text.strip())
                        notice_data["ra"] = ra_val
                        notice_data["dec"] = dec_val
                    except Exception:
                        pass  # Skip if RA/Dec parsing fails
                
                # Extract ERROR RADIUS if available
                if error_idx >=0 and error_idx<len(cells):
                    notice_data['error']=float(cells[error_idx].text.strip())
                    
                # Extract trigger ID/name if available
                if trigger_idx >= 0 and trigger_idx < len(cells):
                    trigger_id = cells[trigger_idx].text.strip()
                    if trigger_id[-4:] == ' XML':
                        notice_data["trigger_id"] = trigger_id[:-4]
                    else:
                        notice_data["trigger_id"] = trigger_id                    
                    
                    # Try to extract URL if available
                    if cells[trigger_idx].find('a'):
                        try:
                            href = cells[trigger_idx].find('a')['href']
                            notice_data["url"] = f"{BASE_URL}{href}" if not href.startswith('http') else href
                        except Exception:
                            pass
                
                notices.append(notice_data)
    
    except Exception as e:
        print(f"\033[91mError parsing {rel_link}: {str(e)}\033[0m")
    
    return notices

def worker():
    """
    Worker function for thread pool to process mission pages
    """
    while True:
        item = q.get()
        try:
            mission_link, start_time, end_time = item
            notices = parse_mission_notices(mission_link, start_time, end_time)
            
            if notices:
                with lock:
                    all_notices.extend(notices)
                print(f"Found {len(notices)} notices in {mission_link}")
            else:
                print(f"No notices found in {mission_link}")
        except Exception as e:
            print(f"Error processing {item}: {str(e)}")
        finally:
            q.task_done()

def fetch_all_notices(start_time: Time, end_time: Time, num_threads: int = 5):
    """
    Fetch all notices from all missions between start_time and end_time
    
    Args:
        start_time: Start time to filter notices
        end_time: End time to filter notices
        num_threads: Number of threads to use for concurrent processing
    """
    global all_notices
    all_notices = []
    
    # Start worker threads
    for _ in range(min(num_threads, len(links))):
        Thread(target=worker, daemon=True).start()
    
    # Add mission pages to the queue
    for link in links:
        q.put((link, start_time, end_time))
    
    # Wait for all tasks to complete
    q.join()
    
    # Sort notices by time
    all_notices.sort(key=lambda x: x["time"])
    
    return all_notices

def save_to_sql(notices: List[Dict[str, Any]], db_file: str = "/home/czti/grb_search/all_gcn_kafka_alerts.db"):
    """
    Save notices to a SQLite database table
    
    Args:
        notices: List of notice dictionaries
        db_file: Path to SQLite database file
    """
    if not notices:
        print("No notices found to save")
        return
    
    try:
        import sqlite3
        
        # Connect to SQLite database (creates file if it doesn't exist)
        conn = sqlite3.connect(db_file)
        cursor = conn.cursor()
        
        # Create table if it doesn't exist
        cursor.execute('''
            CREATE TABLE IF NOT EXISTS notices (
            time text,
            mission text,
            channel_name text,
            event_ID text,
            ra float,
            dec float,
            error_radius float,
            url text,
            triggered BIT,
            nature text,
            recvTime text,
            astrosat_time float,
            PRIMARY KEY(event_ID)
            )
        ''')
        
        # Clear existing data and insert new records
        # cursor.execute('DELETE FROM gcn_notices')
        
        # Insert notices
        for notice in notices:
            cursor.execute('''
                INSERT OR REPLACE INTO notices (time, mission, event_ID, channel_name, ra, dec, error_radius, url, triggered, nature, recvTime, astrosat_time)
            VALUES (?,?,?,?,?,?,?,?,?,?,?,?)
            ''', (
                notice.get('time'),
                notice.get('mission'),
                notice.get('trigger_id'),
                notice.get('channel_name'),
                notice.get('ra'),
                notice.get('dec'),
                notice.get('error'),  
                notice.get('url'),
                0,
                notice.get('Nature'),
                datetime.now().isoformat(),
                notice.get('astrosat_time')
            ))
        
        # Commit changes and close connection
        conn.commit()
        conn.close()
        
        print(f"Successfully saved {len(notices)} notices to SQLite database: {db_file}")
        print(f"Table: notices")
        
    except ImportError:
        print("Error: sqlite3 module not available")
    except Exception as e:
        print(f"Error saving to database: {str(e)}")

def save_to_csv(notices: List[Dict[str, Any]], csv_file):
        df = pd.DataFrame(notices)
        df.to_csv(csv_file, index=False, mode='a', header=not os.path.isfile(csv_file))

def main():
    parser = argparse.ArgumentParser(description='Fetch GCN notices between two dates and save to SQLite database')
    parser.add_argument('--start', type=str,
                        help='Start time in ISO format (YYYY-MM-DDTHH:MM:SS)')
    parser.add_argument('--end', type=str,
                        help='End time in ISO format (YYYY-MM-DDTHH:MM:SS)')
    parser.add_argument('--database', type=str, default='/home/czti/grb_search/all_gcn_kafka_alerts.db',
                        help='Output SQLite database file path (default: /home/czti/grb_search/all_gcn_kafka_alerts.db)')
    parser.add_argument('--csv', type=str, help='Output CSV file path')
    parser.add_argument('--threads', type=int, default=5,
                        help='Number of concurrent threads to use (default: 5)')
    
    args = parser.parse_args()
    
    try:
        start_time = Time(args.start, format='isot', scale='utc')
        end_time = Time(args.end, format='isot', scale='utc')
    except Exception as e:
        print(f"Error parsing time: {str(e)}")
        print("Please enter times in ISO format, e.g., 2024-01-01T10:00:00")
        return
    
    if end_time <= start_time:
        print("End time must be after start time")
        return
    
    print(f"Fetching GCN notices from {start_time.isot} to {end_time.isot}")
    
    notices = fetch_all_notices(start_time, end_time, args.threads)
    print(notices[:5])  # Print first 5 notices for quick check
    print(f"Found {len(notices)} notices in total")
    
    save_to_sql(notices, args.database)
    # save_to_csv(notices, args.csv)


if __name__ == "__main__":
    main()
