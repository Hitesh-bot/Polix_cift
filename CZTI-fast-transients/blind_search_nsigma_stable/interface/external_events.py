
from flask import Blueprint, render_template, request, redirect, url_for, flash, send_from_directory, abort
from datetime import datetime, timedelta
from .database import external_coinsidence_manager, triggered_search_manager
from .utility_manager import UtilityManager
from .config import external_coinsidence_database_path, base_dir, data_products_path
import os
import re, yaml

external_events_bp = Blueprint('external_events', __name__, template_folder='templates/external_events')

ext_co_manager_object = external_coinsidence_manager(external_coinsidence_database_path)

config = yaml.safe_load(open(os.path.join(base_dir, 'config.yaml')))
print("Config loaded in external_events.py:", config.get('triggered_db'))  # Debugging output
triggered_events_manager = triggered_search_manager(config.get('triggered_db'))

def iso_to_eventid(iso):
    # Converts ISO string like '2025-03-25T04:06:11.110' to 'ET20250325T040611'
    dt = datetime.strptime(iso[:19], "%Y-%m-%dT%H:%M:%S")
    return f"ET{dt.year}{dt.month:02d}{dt.day:02d}T{dt.hour:02d}{dt.minute:02d}{dt.second:02d}"

@external_events_bp.route('/external_trigger_scan', methods=['GET', 'POST'])
def external_trigger_scan():
    """Show the external trigger scan form and handle form submission, redirecting to results."""
    if request.method == 'POST':
        # Handle form submission: parse dates and redirect with params
        custom_range = request.form.get("custom_range")
        if custom_range and custom_range != "custom":
            end_date = datetime.now()
            if custom_range == "last_day":
                start_date = end_date - timedelta(days=1)
            elif custom_range == "last_week":
                start_date = end_date - timedelta(weeks=1)
            elif custom_range == "last_month":
                start_date = end_date - timedelta(days=30)
            elif custom_range == "last_3_months":
                start_date = end_date - timedelta(days=90)
            elif custom_range == "last_6_months":
                start_date = end_date - timedelta(days=180)
            elif custom_range == "last_year":
                start_date = end_date - timedelta(days=365)
            else:
                flash("Invalid date range selection.", 'error')
                return render_template('external_events/homepage_external_trigger.html')
            # Format both as ISO string with ms: YYYY-MM-DDTHH:MM:SS.sss
            start_iso = start_date.strftime('%Y-%m-%dT00:00:00.000')
            end_iso = end_date.strftime('%Y-%m-%dT23:59:59.999')
        else:
            start_date = request.form.get("startdate")
            end_date = request.form.get("enddate")
            if not start_date or not end_date:
                flash("Please provide both start and end dates.", 'error')
                return render_template('external_events/homepage_external_trigger.html')
            # Parse as date, then add time as 00:00:00.000 for start, 23:59:59.999 for end
            start_iso = f"{start_date}T00:00:00.000"
            end_iso = f"{end_date}T23:59:59.999"
        # Pass ISO strings as query params to the results page
        # print("\nStart ISO:", start_iso)
        # print("End ISO:", end_iso, "\n----------------")
        return redirect(url_for('external_events.scanning_page_external_triggers', 
                                startdate=start_iso, 
                                enddate=end_iso,
                                
                                ))
    return render_template('external_events/homepage_external_trigger.html')
@external_events_bp.route('/all_external_events')
def all_external_events():
    """Display all external events in the database with pagination."""
    page = int(request.args.get('page', 1))
    per_page = int(request.args.get('per_page', 25))
    offset = (page - 1) * per_page
    try:
        # Fetch total count
        total_count = ext_co_manager_object.count_all_events()
        print(f"Total external events in DB: {total_count}")  # Debugging output
        # Fetch paginated events
        events = ext_co_manager_object.fetch_all_events(limit=per_page, offset=offset)
    except Exception as e:
        flash(f"Error fetching external events: {str(e)}", 'error')
        return redirect(url_for('external_events.external_trigger_scan'))
    total_pages = (total_count + per_page - 1) // per_page
    return render_template('external_events/all_external_events.html',
                           events=events,
                           page=page,
                           per_page=per_page,
                           total_pages=total_pages)

@external_events_bp.route('/scanning_page_external_triggers')
def scanning_page_external_triggers():
    """Fetch and display results for external triggered events based on ISO date range from query params."""
    print("==============================Entering scanning_page_external_triggers route=============================")
    start_iso = request.args.get('startdate')
    end_iso = request.args.get('enddate')
    print(f"Received date range - Start: {start_iso}, End: {end_iso}")  # Debugging output
    
    if not start_iso or not end_iso:
        flash("Missing date range for search.", 'error')
        return redirect(url_for('external_events.external_trigger_scan'))
    
    print(f"Fetching triggered events between: {start_iso} and {end_iso}")  # Debugging output
    
    # Fetch raw events from database
    try:
        print("++++++++++++++++++++++++Using triggered_events_manager object++++++++++++++++++++++++")
        raw_events = triggered_events_manager.fetch_triggered_searches(start_iso, end_iso)
        print(f"Fetched {len(raw_events)} raw events from database.")  # Debugging output
        ext_co_manager_object.log_db_access(
            action=f"Fetch external triggered events",
            table_accessed="triggered_searches",
            query_type="SELECT"
        )
    except Exception as e:
        ext_co_manager_object.log_db_access(
            action="Fetch external triggered events failed",
            table_accessed="triggered_searches", 
            query_type="SELECT",
            status="error"
        )
        flash(f"Error fetching external events: {str(e)}", 'error')
        return redirect(url_for('external_events.external_trigger_scan'))

    triggered_events = []

    # Process fetched data similar to scan_superevents
    for raw_event in raw_events:
        event_dict = dict(raw_event)  # Convert to mutable dict
        eventid = event_dict['ET_name']
        # print(f"\nProcessing event: {eventid}")  # Debugging output
        
        # Build paths for PNG files
        prod_dir = os.path.join(data_products_path, 'external_triggers', eventid[2:6], eventid, 'products')
        
        # Define time bins for each detector type
        czt_bins = ['0.064', '1.024']
        veto_bins = ['1.0', '4.0']
        
        # Initialize PNG lists
        czt_pngs = []
        veto_pngs = []
        angles_file = []

        # Search for CZTI PNGs (in main products directory)
        if os.path.isdir(prod_dir):
            for fname in os.listdir(prod_dir):
                for tbin in czt_bins:
                    # Example: S459617211.0_Z_0.064s.png
                    if fname.endswith('.png') and '_Z_' in fname and f'_{tbin}s' in fname:
                        czt_pngs.append((tbin, fname))
                        # print(f"Found CZTI PNG: {fname}")  # Debugging output
            
                # Search for Veto PNGs (in timebin subdirectories)
                for tbin in veto_bins:
                    # for fname in os.listdir(prod_dir):
                        # Example: S459617211.0_V_1.0s.png
                        if fname.endswith('.png') and '_V_' in fname and f'_{tbin}s' in fname:
                            veto_pngs.append((tbin, fname))
                            # print(f"Found Veto PNG: {fname}")  # Debugging output

                if fname.endswith('Angles.txt'):
                    angles_file = fname
                    print(f"Found Angles file for {eventid}: {angles_file}")  # Debugging output
                # else:
                #     angles_file = None
                #     # print(f"No Angles file found for this event {eventid} and {fname}")  # Debugging output

        # Create processed event entry similar to superevents.append()
        
        # Process mission names and notice links
        mission_links = []
        missionname_str = event_dict.get('missionname', '')
        linktonotice_str = event_dict.get('linktonotice', '')
        print(f"Raw mission names: {missionname_str}")  # Debugging output
        print(f"Raw notice links: {linktonotice_str}")  # Debugging
        if missionname_str and linktonotice_str:
            # Split by comma and strip whitespace
            missions = [m.strip() for m in missionname_str.split(',')]
            links = [l.strip() for l in linktonotice_str.split(',')]
            print(f"Missions stripped: {missions}")  # Debugging output
            print(f"Links stripped: {links}")  # Debugging output
            # Pair up missions with their corresponding links
            for i, mission in enumerate(missions):
                print(f"Mission {i}: {mission}")  # Debugging output
                if i < len(links) and links[i]:  # Check if corresponding link exists
                    mission_links.append({
                        'name': mission,
                        'link': links[i]
                    })
                else:
                    mission_links.append({
                        'name': mission,
                        'link': None
                    })
        elif missionname_str:
            # If only mission names exist (no links)
            missions = [m.strip() for m in missionname_str.split(',') if m.strip()]
            for mission in missions:
                mission_links.append({
                    'name': mission,
                    'link': None
                })
        
        triggered_events.append({
            'eventid': eventid,
            'ET_name': eventid,  # Keep original field name for compatibility
            'triggertime_isot': event_dict['triggertime_isot'],
            'missionname': event_dict.get('missionname', 'N/A'),
            'mission_links': mission_links,  # New processed field
            'linktonotice': event_dict.get('linktonotice', None),
            'nature': event_dict.get('nature', 'N/A'),
            'status': event_dict.get('status', 'N/A'),
            'blindsearch_coincidences': event_dict.get('blindsearch_coincidences', 'N/A'),
            'angles_file': angles_file,
            'czt_pngs': czt_pngs,
            'veto_pngs': veto_pngs,
            # Add any other fields you need from the raw event
            **{k: v for k, v in event_dict.items() if k not in ['ET_name', 'triggertime_isot', 'missionname', 'linktonotice', 'nature', 'status', 'blindsearch_coincidences']}
        })
    #print the list of all the veto_pngs
    for event in triggered_events:
        # print(f"Event ID: {event['eventid']}, Veto PNGs: {event['veto_pngs']}")
        print("the events having the angle file are::", event['eventid'], event['angles_file'])
    # Debugging print
    print(f"DEBUG: Retrieved {len(triggered_events)} external events")

    return render_template('external_events/scanning_page_external_trigger.html', triggered_events=triggered_events)


@external_events_bp.route('/inspect_external_event_<ET_name>')
def inspect_external_event(ET_name):
    """Inspection page for a single external triggered event, with product PNG/PDF display."""
    print("==============================Entering inspect_external_event route=============================")
    
    event_data = triggered_events_manager.fetch_trigger_event_by_id(ET_name)
    print("Obsid from event_data:", event_data.get('obsid', None))  # Debugging output
    if not event_data:
        flash('Event not found for inspection.', 'error')
        print("=============================End of inspect_external_event route=============================")
        return redirect(url_for('external_events.external_trigger_scan'))
    
    triggertime = event_data.get('triggertime_isot', None)
    print("\ninspect_external_event route\nET_name:", ET_name, "\ntriggertime_isot:", triggertime)  # Debugging output
    
    # Use event_data directly as it contains all the required fields
    event = event_data
    matched_files = []
    angles_file = None
    
    eventid = ET_name
    # --- Begin: Fetch T90 results for this event ---
    t90_results = []
    if triggertime:
        year = triggertime[:4]  # Extract year from the ISO string
        print("year::", year)  # Debugging output
        event_manager = UtilityManager(None)
        supereventid = event_data.get('blindsearch_coincidences')
        print("lkjh Fetching T90 results for event:", eventid)  # Debugging output
        t90_results = event_manager.parse_external_t90_results(year, eventid, supereventid)
    # --- End: Fetch T90 results ---

    # --- Begin: Fetch PNG/PDF products ---
    if triggertime:
        # eventid = iso_to_eventid(triggertime)
        print("eventid::", eventid)
        print("base_dir::", base_dir)
        prod_dir = os.path.join(data_products_path, 'external_triggers',
                                eventid[2:6], eventid, 'products')
        print("prod_dir::", prod_dir)
        
        if os.path.exists(prod_dir):
            png_files = {}
            pdf_files = {}
            counter = 0
            
            for file in os.listdir(prod_dir):
                counter += 1
                if file.endswith('.png'):
                    key = file.rsplit('.', 1)[0]  # e.g., S476164641.3_V_1.0s
                    png_files[key] = file
                elif file.endswith('.pdf'):
                    key = file.rsplit('_', 1)[0]
                    print("key::", key)
                    pdf_files[key] = file
                elif file.endswith('Angles.txt'):
                    angles_file = file
                    
            print("Angles file:", angles_file)  # Debugging output
            print("PNG files:", png_files)  # Debugging output  
            print("PDF files:", pdf_files)
            print("counter::", counter) # Debugging output
            
            # Match PNG and PDF by key
            for key, png in png_files.items():
                pdf = pdf_files.get(key, None)
                matched_files.append({
                    'png': png,
                    'pdf': pdf
                })
                
            # Sort files by detector type and bin size
            def get_sort_key(file_dict):
                # Example key: S476164641.3_V_1.0s
                key = file_dict['png'].rsplit('.', 1)[0]
                parts = key.split('_')
                if len(parts) >= 3:
                    detector = parts[1]  # 'Z' or 'V'
                    bin_size_str = parts[2].replace('s', '').replace('.png', '')
                    try:
                        bin_size = float(bin_size_str)
                    except ValueError:
                        bin_size = 0
                    # czt (Z) first, then veto (V)
                    return (detector != 'Z', bin_size)
                return (0, 0)
            matched_files.sort(key=get_sort_key)
    # --- End: Fetch PNG/PDF products ---
    
    # Add angles_file to event data for template access
    event['angles_file'] = angles_file
    
    # Generate DQR link if obsid is available
    obsid = event_data.get('obsid', None)
    orbit = int(event_data.get('orbit', None))
    dqr_link = None
    if obsid and triggertime:
        year = triggertime[:4]
        dqr_link = f"https://astrosat.iucaa.in/czti_dqr/{year}/{obsid}_{orbit}/index.html"
        print("DQR link:", dqr_link)  # Debugging output
    print("=============================End of inspect_external_event route=============================")
    return render_template('external_events/ext_inspect/inspect_external_event.html', 
                           event=event, 
                           matched_files=matched_files, 
                           t90_results=t90_results, 
                           year=year if triggertime else None, 
                           trigger_id=eventid if triggertime else None,
                           angles_file=angles_file,
                           dqr_link=dqr_link
                           )

@external_events_bp.route('/external_trigger_product/<triggertime>/<filename>')
def serve_external_product(triggertime, filename):
    """Serve PNG/PDF product files for an external triggered event."""
    print("-------------------------------Entering serve_external_product route-------------------------------------")
    print("triggertime:", triggertime)
    eventid = iso_to_eventid(triggertime)
    prod_dir = os.path.join(data_products_path, 'external_triggers',
                        triggertime[:4], eventid, 'products')
    print("Serving product from directory:", prod_dir)  # Debugging output
    return send_from_directory(prod_dir, filename)

@external_events_bp.route('/serve_external_t90_pdf/<eventid>/<subdir>/<filename>')
def serve_external_t90_pdf(eventid, subdir, filename):
    """Serve T90 PDF result files for external events."""
    # Build the path to the PDF file
    pdf_dir = os.path.join(data_products_path, 'external_triggers', eventid[2:6], eventid, 't90results', subdir)
    file_path = os.path.join(pdf_dir, filename)
    print(f"Serving external T90 PDF: {file_path}")
    if not os.path.isdir(pdf_dir):
        return f"Directory does not exist: {pdf_dir}", 404
    if not os.path.isfile(file_path):
        return f"File not found: {file_path}", 404
    return send_from_directory(pdf_dir, filename)

@external_events_bp.route('/external_trigger_png/<eventid>/<timebin>/<filename>')
def serve_external_trigger_png(eventid, timebin, filename):
    """Serve PNG files for two time binnings from the products directory."""
    # print("-------------------------------Entering serve_external_trigger_png route-------------------------------------")
    # print(f"eventid: {eventid}, timebin: {timebin}, filename: {filename}")
    
    # Build the products directory path
 
    base_prod_dir = os.path.join(data_products_path, 'external_triggers', eventid[2:6], eventid, 'products')
    # print(f"Serving PNG from directory: {base_prod_dir}")  # Debugging output
    return send_from_directory(base_prod_dir, filename)

@external_events_bp.route('/external_trigger_angles/<filename>/<eventid>')
def serve_external_trigger_angles(filename, eventid):

    """Serve angles files for external triggered events."""
    print("-------------------------------Entering serve_external_trigger_angles route-------------------------------------")
    print(f"eventid: {eventid}")

    # Build the angles directory path
    angles_dir = os.path.join(data_products_path, 'external_triggers', eventid[2:6], eventid, 'products')
    print(f"Serving angles from directory: {angles_dir}")  # Debugging output
    return send_from_directory(angles_dir, filename)

@external_events_bp.route('/external_trigger_plots/<eventid>/<filename>/<detector>/<timebin>/<eband>/<quadrant>')
def serve_plots(eventid, filename   , detector, timebin, eband, quadrant):
    """Serve plot files for external triggered events."""
    print("-------------------------------Entering serve_plots route-------------------------------------")
    print(f"eventid: {eventid}, filename: {filename}, detector: {detector}, timebin: {timebin}, eband: {eband}, quadrant: {quadrant}")

    # Build the plots directory path
    plots_dir = os.path.join(data_products_path, 'external_triggers', eventid[2:6], eventid, 'products', 'plots')
    print(f"Serving plots from directory: {plots_dir}")  # Debugging output
    return send_from_directory(plots_dir, filename)
