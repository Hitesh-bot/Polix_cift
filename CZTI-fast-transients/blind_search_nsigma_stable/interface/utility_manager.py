import numpy as np
from astropy.table import Table
import os
import subprocess
import re, glob, os, json, sys, csv
from flask import session, flash
from .generate_gcn import GCNGenerator
import plotly.graph_objs as go
from plotly.utils import PlotlyJSONEncoder
from astropy.io import fits
from .database import EventDatabaseManager
# base_dir = os.path.dirname(os.path.abspath(__file__))
from .config import base_dir, event_db_path, data_products_path, orbit_info_path, external_triggers_products_path
import sqlite3
# sys.path.append("/home/sandesh/Desktop/grb/Analysis/T90_analysis")
# from sandesh import base_dir



class UtilityManager:
    def __init__(self, db_manager):
        self.db_manager = db_manager
        # Path to the T90_analysis directory (where run_t90.py and results/ live)
        self.T90_ANALYSIS_DIR = os.path.expanduser("~/Desktop/grb/Analysis/T90_analysis")
        # Path to the results directory
        self.RESULTS_DIR = os.path.join(self.T90_ANALYSIS_DIR, "results")
        # Ensure results directory exists
        os.makedirs(self.RESULTS_DIR, exist_ok=True)

    def get_files(self, superevent_id):

        """Retrieve associated PNG and PDF files for a given superevent.
        
            superevent_id (str)
            
        Returns:
            list: A list of tuples containing matched (png_file, pdf_file) pairs
                Returns empty list if directory doesn't exist
        """
        print("#############################Enterd get_files###########################")
        event_db_manager = EventDatabaseManager(event_db_path)  

        mdb = event_db_manager.connect()
            # Set the row factory to sqlite3.Row
        mdb.row_factory = sqlite3.Row
        cur = mdb.cursor()

        cur.execute("SELECT * FROM superevents WHERE super_eventid=?", (superevent_id,))
        result = cur.fetchall()
        print("The result headders are : ", result[0].keys())
        orbit = result[0]["orbit"]  # Corrected from result[0]("orbit")
        print("the orbit is : ", orbit)

        orbit_path = result[0]["orbit_path"]
        print("The orbit path is : ", orbit_path)

        extracted_orbit_path = orbit_path.split("/level2/", 1)[-1]
        # Use data_products_path from config.py for portability
        path_to_orbit_file = os.path.join(data_products_path, extracted_orbit_path)
        event_dir = os.path.join(path_to_orbit_file, 'events', superevent_id)
        print("The event dir is :: ",event_dir)
        if not os.path.exists(event_dir):
            print("Directory {} does not exist!".format(event_dir))
            return []
        
        png_files = {}
        pdf_files = {}
        
        for file in os.listdir(event_dir):
            # print(f"Found file: {file}")  # Debugging line
            
            if file.endswith(".png"):
                key = file.rsplit(".", 1)[0]  # Remove extension
                png_files[key] = file
            
            elif file.endswith("_lightcurves.pdf"):
                key = file.rsplit("_lightcurves", 1)[0]  # Normalize PDF key
                pdf_files[key] = file
        
        matched_files = []
        for key, png in png_files.items():
            pdf = pdf_files.get(key, None)
            parts = key.split("_")
            detector = "czt" if parts[1] == "Z" else "veto"
            bin_size = parts[2].replace("s", "")
            energy_band = "3" if detector == "czt" else "0"
            matched_files.append({
                "png": png,
                "pdf": pdf,
                "detector": detector,
                "bin_size": bin_size,
                "energy_band": energy_band,
                "orbit": orbit,
                "quadrants": [0, 1, 2, 3]
            })



        def get_sort_key(file_dict):
            # Example filename: S459774534.38_Z_0.256s.png
            png_name = file_dict["png"]
            parts = png_name.split('_')
            if len(parts) >= 3:
                detector = parts[1]  # 'Z' or 'V'
                bin_size_str = parts[2].replace('s.png', '').replace('s', '')
                try:
                    bin_size = float(bin_size_str)
                except ValueError:
                    bin_size = 0
                # czt (Z) first, then veto (V)
                return (detector != 'Z', bin_size)
            return (0, 0)
        
        # Sort the files
        matched_files.sort(key=get_sort_key)
        print("Matched files after sorting:", matched_files)  # Debugging line
        print("#############################Exit get_files###########################")
        return matched_files



    def fetch_superevent_data(self, superid):
        try:
            txtf = open(f'/home/sandesh/Desktop/flask/CZTI-fast-transients/grb_search/interface/static/pdffiles/{superid}/stats.txt', 'r').readlines()
            bestbin = float(txtf[2].split()[1])
            statcsv = Table.read(f'/home/sandesh/Desktop/flask/CZTI-fast-transients/grb_search/interface/static/pdffiles/{superid}/statfile.csv')
            statcsv = statcsv[statcsv['binning size'] == bestbin]
            
            if bestbin == 0.1:
                t90_czt = np.round(statcsv['t90'], 2)[0]
                t90_veto = "-"
            else:
                t90_czt = np.round(statcsv[statcsv['lctype'] == 'czti']['t90'], 2)[0]
                t90_veto = np.round(statcsv[statcsv['lctype'] == 'veto']['t90'], 2)[0]

        except Exception as e:
            # print(f"Error fetching event data: {e}")
            txtf, bestbin, t90_czt, t90_veto = [], 1.0, "-", "-"
        
        return txtf, bestbin, t90_czt, t90_veto

    def update_category(self, superevent_id, category):
        """Update the category/tag of a superevent in the database."""
        try:
            # Handle "None" category case
            if category == "None":
                category = None
            print(f"Updating category for {superevent_id} to {category}")   
            query = "UPDATE superevents SET status = ? WHERE super_eventid = ?"
            params = (category, superevent_id)
            # print(f"Executing query: {query} with params: {params}")
            # Use the db_manager's execute_query method with logging
            self.db_manager.log_db_access(
                action=f"Update category to {category} for superevent {superevent_id}",
                user_email=session.get('email'),  # Get email from session
                table_accessed="superevents",
                query_type="UPDATE"
            )
            success = self.db_manager.execute_query(query, params)
            
            if not success:
                self.db_manager.log_db_access(
                    action=f"Failed to update category for superevent {superevent_id}",
                    user_email=session.get('email'),  # Get email from session
                    table_accessed="superevents",
                    query_type="UPDATE",
                    status="error"
                )
            # print(f"Category update for {superevent_id}: {success}")
            if success:
                flash(f'Category updated to: {category if category else "No category"}', 'success')
                return True
            else:
                flash('Failed to update category - database error', 'error')
                return False
                
        except Exception as e:
            self.db_manager.log_db_access(
                action=f"Error updating category: {str(e)}",
                user_email=session.get('email'),  # Get email from session
                table_accessed="superevents",
                query_type="UPDATE",
                status="error"
            )
            flash(f'An error occurred while updating category: {str(e)}', 'error')
            return False
        
    def run_t90(self, superevent_id, form_data, use_quads=None, exclude_quads=None):
        """Execute the T90 calculation for a given super event.

        Args:
            superevent_id (str): ID of the superevent
            form_data (dict): Form data containing T90 calculation parameters
            use_quads (list): List of quads to use
            exclude_quads (list): List of quads to exclude
            
        Returns:
            dict: Dictionary containing 'output' and 'error' keys with process results
        """
        # The subprocess-based logic is now deprecated and commented out.
        # The new logic should be handled in the Flask route using the T90 class directly.
        # See inspect.py for the new workflow.
        pass



    def parse_t90_results(self, superevent_id, t90_file_path):
        """Parse T90 result files and return structured data for display."""
        # print(f"Parsing T90 results for superevent {superevent_id}")
        results = []

        print("========================================================")
        print(f"Base path for T90 results: {t90_file_path}")

        # Find all txt files
        txt_files = glob.glob(f"{t90_file_path}/*.txt")
        print(f"Found {len(txt_files)} T90 result files for superevent {superevent_id}")
        try:
            self.db_manager.log_db_access(
                action=f"Parse T90 results for superevent {superevent_id}",
                user_email=session.get('email'),  # Get email from session
                table_accessed="t90results",
                query_type="READ"
            )
            for txt_file in txt_files:
                # try:
                    # Extract detector type and bin size from filename
                    filename = os.path.basename(txt_file)
                    #t90_47750_1.0_veto_14.03.txt
                    match = re.match(r't90_(\d+)_(\d+\.\d+)_(czt|veto)_(.+)\.txt', filename)
                    # print(f"Processing file: {filename}")
                    if not match:
                        continue
                        
                    bin_size = match.group(2)
                    detector = match.group(3).upper()  # Convert to uppercase (CZT/VETO)
                    txt_filename = filename  # Store the original txt filename
                    pdf_filename = filename.replace('.txt', '.pdf')
                    # print(f"Detector: {detector}, Bin Size: {bin_size}, PDF Filename: {pdf_filename}")
                    # Verify PDF exists
                    pdf_exists = os.path.exists(os.path.join(t90_file_path, pdf_filename))

                    # Parse the txt file
                    with open(txt_file, 'r') as f:
                        content = f.read()
                        
                    data = {
                        'detector': detector,
                        'bin_size': bin_size,
                        'original_bin_size': match.group(2),
                        'pdf_filename': pdf_filename if pdf_exists else None,
                        'txt_filename': txt_filename,
                        'pdf_exists': pdf_exists
                    }
                    
                    # Extract values using regex
                    patterns = {
                        'quad_used': r'Quadrants Used:\s*\[([^\]]+)\]',
                        't90': r'T90:\s*([\d\.]+|nan)\s*\(\+([\d\.]+|nan)\s*-([\d\.]+|nan)\)\s*s',
                        'rejected_ratio': r'Fraction of T90 measurements rejected\s*=\s*([\d\.]+)%',
                        'peak_time': r'Time of Peak Rate:\s*([\d\.]+|nan)',
                        'bg_rate': r'Background Rate:\s*([\d\.]+|nan)\s*\(\+([\d\.]+|nan)\s*-([\d\.]+|nan)\)\s*counts/s',
                        'peak_rate': r'Peak Rate above Background:\s*([\d\.]+|nan)\s*\(\+([\d\.]+|nan)\s*-([\d\.]+|nan)\)\s*counts/s',
                        'total_counts': r'Total Counts:\s*([\d\.]+|nan)\s*\(\+([\d\.]+|nan)\s*-([\d\.]+|nan)\)\s*counts'
                    }

                    def safe_float(val):
                        try:
                            return float(val)
                        except (ValueError, TypeError):
                            return None

                    for key, pattern in patterns.items():
                        match = re.search(pattern, content)
                        if match:
                            if key == 'quad_used':
                                data[key] = match.group(1)
                            elif key in ['t90', 'bg_rate', 'peak_rate', 'total_counts']:
                                val = safe_float(match.group(1))
                                data[key] = {
                                    'value': f"{val:.2f}" if val is not None else str(match.group(1)),
                                    'error_plus': safe_float(match.group(2)) if len(match.groups()) > 1 else None,
                                    'error_minus': safe_float(match.group(3)) if len(match.groups()) > 2 else None
                                }
                            else:
                                data[key] = match.group(1)

                 
                    results.append(data)
                    
                # except Exception as e:
                    # print(f"Error parsing {txt_file}: {str(e)}")

            # Sort results: CZT first, then VETO, each group sorted by bin_size
            results.sort(key=lambda x: (x['detector'] != 'CZT', x['bin_size']))
            
            # Convert bin_size back to string for display
            for result in results:
                result['bin_size'] = result['original_bin_size']
                
            print("parse_t90_results returning:", results)
            print("==========================Exit parse t90===============================")
            return results

        except Exception as e:
            self.db_manager.log_db_access(
                action=f"Failed to parse T90 results: {str(e)}",
                user_email=session.get('email'),  # Get email from session
                table_accessed="t90results",
                query_type="READ",
                status="error"
            )
            # print(f"Error parsing T90 results: {str(e)}")
            return []


        

    
        
    def generate_gcn(self, form_data):
        """Generate GCN draft using form data."""
        try:
            # Create GCN generator instance
            grb_name = form_data.get('grb_name')
            self.db_manager.log_db_access(
                action=f"Generate GCN for {grb_name}",
                user_email=session.get('email'),  # Get email from session
                table_accessed="gcn",
                query_type="CREATE"
            )
            gcn_gen = GCNGenerator(form_data)
            
            # Generate text
            draft = gcn_gen.generate_full_text()
            
            # Save to file
            save_path = f"/home/sandesh/Desktop/grb/Analysis/grb_data/{grb_name}/{grb_name}_DetectionMail.txt"
            os.makedirs(os.path.dirname(save_path), exist_ok=True)
            
            with open(save_path, 'w') as f:
                f.write(draft)
                
            return {
                'success': True,
                'draft': draft
            }
            
        except Exception as e:
            self.db_manager.log_db_access(
                action=f"Failed to generate GCN: {str(e)}",
                user_email=session.get('email'),  # Get email from session
                table_accessed="gcn",
                query_type="CREATE",
                status="error"
            )
            # print(f"Error generating GCN: {str(e)}")
            return {
                'success': False,
                'error': str(e)
            }


    def get_dqr_link(self, orbit):
        """
        Fetch the DQR (Data Quality Report) link for a given orbit number.
        
        Args:
            orbit (str): The orbit number to fetch the DQR for
            
        Returns:
            tuple: (dqr_link, error_message) where dqr_link is the URL if found, 
                or None if not found, and error_message is None if successful
        """

        
        print(f"Fetching DQR link for orbit {orbit}")
        try:
            # Assuming base_dir is defined in your UtilityManager class
            print(f"Base directory: {base_dir}")
            csv_path = orbit_info_path  # Use orbit_info_path from config.py
            print(f"CSV path: {csv_path}")
            with open(csv_path, 'r') as csvfile:
                reader = csv.DictReader(csvfile)
                print(f"\nCSV headers: {reader.fieldnames}")
                for row in reader:
                    if row['obsname'].endswith(f"_{orbit}"):
                        orbit_info = row
                        year = row['obsname'].split('_')[0][:4]
                        print(f"Found orbit {orbit} in CSV: {row['obsname']} and the link is https://astrosat.iucaa.in/czti_dqr/{year}/{row['obsname']}/index.html")
                        return (
                            f"https://astrosat.iucaa.in/czti_dqr/{year}/{row['obsname']}/index.html",
                            orbit_info
                        )
            print(f"No information found for orbit {orbit}")
            return None, f"No information found for orbit {orbit}"
            
        except Exception as e:
            return None, f"Error reading CSV file: {str(e)}"


    def generate_lc_plot(
        self,
        detector,
        bin_size,
        energy_band,
        orbit,
        extracted_orbit_path,
        quadrants,
        superevent_id=None,
        highlight_time=None,
    ):
        """
        Generate a Plotly figure for the selected FITS files and quadrants.

        Args:
            detector (str): The detector type ('CZT' or 'VETO').
            bin_size (str): The bin size.
            energy_band (str): The energy band.
            orbit (str): The orbit number.
            quadrants (list): List of selected quadrants.

        Returns:
            go.Figure: The generated Plotly figure.
        """
        # Base directory path
        print(f"Generating lightcurve plot for superevent {superevent_id}")
        print(f"Generating plot for {detector} with bin size {bin_size}, energy band {energy_band}, orbit {orbit}, extracted_orbit {extracted_orbit_path}, quadrants {quadrants}")
        base_path = os.path.join(
            data_products_path,
            extracted_orbit_path,
            "lcs"
        )
        print(f"Base path for FITS files: {base_path}")

        fig = go.Figure()
        
        quadrant_colors = {0: 'blue', 1: 'orange', 2: 'green', 3: 'red'}
        for q in quadrants:
            color = quadrant_colors.get(int(q), 'gray')
            # Construct the file path for each quadrant
            if detector == "CZT" or detector == "czt":
                fits_file = f"{orbit}_{bin_size}_{energy_band}_Q{q}.lc"
            else:
                if bin_size.isdigit():
                    bin_size = f"{bin_size}.0" #add a .0 if the bin size is an integer
                fits_file = f"{orbit}_veto_{bin_size}_{energy_band}_Q{q}.fits"
            fits_path = os.path.join(base_path, fits_file)
            print(f"Looking for file: {fits_path}")
            if not os.path.exists(fits_path):
                continue
            try:
                with fits.open(fits_path) as hdul:
                    print(f"Processing file: {fits_path}")
                    if detector == "CZT" or detector == "czt":
                        data = hdul[1].data
                        time = data['TIME']
                        rate = data['RATE']
                    else:
                        data = hdul[1].data
                        time = data['time']
                        rate = data['orig_vetocts']
                fig.add_trace(go.Scatter(
                    x=time,
                    y=rate,
                    mode='lines',
                    name=f'Q{q} Rate',
                    line=dict(color=color)
                ))
            except Exception as e:
                print(f"Error processing file {fits_path}: {e}")
                continue

        fig.update_layout(
            title=f"Rate vs Time for Orbit {orbit} ({detector})",
            xaxis_title="Time (s)",
            yaxis_title="Rate (counts/s)",
            template="plotly_dark",
            hovermode='x unified'
        )

        event_time = None
        if highlight_time is not None:
            event_time = float(highlight_time)
        elif superevent_id:
            try:
                event_time = float(str(superevent_id).lstrip('S'))
            except Exception as exc:
                print(f"Could not derive event time from superevent_id: {exc}")

        if event_time is not None:
            fig.add_shape(
                dict(
                    type='line',
                    x0=event_time,
                    x1=event_time,
                    y0=0,
                    y1=1,
                    xref='x',
                    yref='paper',
                    line=dict(color='magenta', width=2, dash='dash'),
                )
            )

            lim = (30 * (float(bin_size)))
            x_min = event_time - lim
            x_max = event_time + lim
            print(f"Setting x-axis range: {x_min} to {x_max} \n with lim = {lim}    ")
            fig.update_xaxes(range=[x_min, x_max])

        # After adding all traces, rescale y-axis to the data in the visible x-range
        if event_time is not None:
            try:
                # Collect all y values within the x range
                y_values = []
                for trace in fig.data:
                    x = trace.x
                    y = trace.y
                    x_min = event_time - 500
                    x_max = event_time + 500
                    y_visible = [y[i] for i in range(len(x)) if x_min <= x[i] <= x_max]
                    y_values.extend(y_visible)
                if y_values:
                    y_min = min(y_values)
                    y_max = max(y_values)
                    fig.update_yaxes(range=[y_min, y_max])
            except Exception as e:
                print(f"Could not rescale y-axis: {e}")

        return fig

    def generate_plot_from_file(self, superevent_id, file_name):
        """
        Generate a lightcurve plot based on the detector and bin size extracted from the file name.

        Args:
            superevent_id (str): The superevent ID.
            file_name (str): The file name to extract bin size and detector type.

        Returns:
            go.Figure: The generated Plotly figure.
        """
        print(f"==============================\nGenerating plot from file: {file_name} for superevent {superevent_id}")
        try:
            # Extract bin size and detector type from the file name
            match = re.match(r'.*_(\d+\.\d+)_(czt|veto).*', file_name)
            if not match:
                raise ValueError("Invalid file name format for extracting bin size and detector type.")
            print(f"match: {match.groups()}")
            bin_size = match.group(1)
            detector = match.group(2).upper()  # Convert to uppercase (CZT/VETO)

            # Set default energy bands
            energy_band = "[20,200]" if detector == "CZT" else "[100,500]"

            # Fetch orbit information from the database
            mdb = self.db_manager.connect()
            mdb.row_factory = sqlite3.Row
            cur = mdb.cursor()
            cur.execute("SELECT orbit FROM superevents WHERE super_eventid=?", (superevent_id,))
            result = cur.fetchone()
            if not result:
                raise ValueError("Orbit information not found for the given superevent ID.")
            orbit = result["orbit"]
            orbit_path = result["orbit_path"]
            extracted_orbit_path = orbit_path.split("/level2/", 1)[-1]

            quadrants = [0, 1, 2, 3]  # Default quadrants to use
            # Generate the lightcurve plot
            return self.generate_lc_plot(detector, bin_size, energy_band, orbit, extracted_orbit_path, quadrants, superevent_id)

        except Exception as e:
            raise ValueError(f"Error generating plot from file: {str(e)}")

    def parse_external_t90_results(self, year, event_id, superevent_id=None):
        """
        Parse T90 result files for external triggers and return structured data for display.
        """
        import re, os
        print("+++++++++++++++++++++++++++++++++++Entered parse_external_t90_results++++++++++++++++++++++++++++++++++++")
        results = []
        if superevent_id :
            base_path = os.path.join(
                external_triggers_products_path,
                year,
                event_id,
                "t90results",
                superevent_id
            )
        else:
            base_path = os.path.join(
                external_triggers_products_path,
                year,
                event_id,
                "t90results"
            )
        print(f"Base path for external T90 results: {base_path}")
        if not os.path.exists(base_path):
            return results
        for subdir in os.listdir(base_path):
            subdir_path = os.path.join(base_path, subdir)
            print(f"Processing subdirectory: {subdir_path}")
            if not os.path.isdir(subdir_path):
                continue
            txt_files = [f for f in os.listdir(subdir_path) if f.endswith('.txt')]
            for txt_file in txt_files:
                filename = os.path.basename(txt_file)
                match = re.match(r't90_(\d+)_([\d\.]+)_(czt|veto)_([\-\d\.]+)\.txt', filename)
                if not match:
                    continue
                orbit = match.group(1)
                bin_size = match.group(2)
                detector = match.group(3).upper()
                pdf_filename = filename.replace('.txt', '.pdf')
                pdf_exists = os.path.exists(os.path.join(subdir_path, pdf_filename))
                
                # Read and parse the txt file content
                with open(os.path.join(subdir_path, txt_file), 'r') as f:
                    content = f.read()
                
                data = {
                    'detector': detector,
                    'bin_size': bin_size,
                    'orbit': orbit,
                    'pdf_filename': pdf_filename if pdf_exists else None,
                    'pdf_exists': pdf_exists,
                    'subdir': subdir,
                    'filename': filename
                }
                
                # Extract values using regex patterns similar to parse_t90_results
                patterns = {
                    'quad_used': r'Quadrants Used:\s*\[([^\]]+)\]',
                    't90': r'T90:\s*([\d\.]+|nan)\s*\(\+([\d\.]+|nan)\s*-([\d\.]+|nan)\)\s*s',
                    'rejected_ratio': r'Fraction of T90 measurements rejected\s*=\s*([\d\.]+)%',
                    'peak_time': r'Time of Peak Rate:\s*([\d\.]+|nan)',
                    'bg_rate': r'Background Rate:\s*([\d\.]+|nan)\s*\(\+([\d\.]+|nan)\s*-([\d\.]+|nan)\)\s*counts/s',
                    'peak_rate': r'Peak Rate above Background:\s*([\d\.]+|nan)\s*\(\+([\d\.]+|nan)\s*-([\d\.]+|nan)\)\s*counts/s',
                    'total_counts': r'Total Counts:\s*([\d\.]+|nan)\s*\(\+([\d\.]+|nan)\s*-([\d\.]+|nan)\)\s*counts'
                }
                
                for key, pattern in patterns.items():
                    match_pattern = re.search(pattern, content)
                    if match_pattern:
                        if key == 'quad_used':
                            data[key] = match_pattern.group(1)
                        elif key in ['t90', 'peak_time']:
                            data[key] = {
                                'value': f"{float(match_pattern.group(1)):.2f}",
                                'error_plus': float(match_pattern.group(2)) if len(match_pattern.groups()) > 1 else None,
                                'error_minus': float(match_pattern.group(3)) if len(match_pattern.groups()) > 2 else None
                            }
                        else:
                            data[key] = match_pattern.group(1)
                
                results.append(data)
        
        # Sort results: CZT first, then VETO, each group sorted by bin_size
        results.sort(key=lambda x: (x['detector'] != 'CZT', float(x['bin_size'])))
        print("+++++++++++++++++++++++++++++++++++Exit parse_external_t90_results++++++++++++++++++++++++++++++++++++")
        return results