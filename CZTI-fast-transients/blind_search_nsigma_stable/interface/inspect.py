# inspect.py
from email.policy import default
from flask import Blueprint, render_template, request, jsonify, flash, send_from_directory, Response
import json, os, yaml, sqlite3, sys
from plotly.utils import PlotlyJSONEncoder
from .utility_manager import UtilityManager
from .database import EventDatabaseManager
from .config import base_dir, event_db_path, data_products_path
from .generate_gcn import GCNGenerator
from T90 import T90
import logging
from astropy.io import fits
import numpy as np
import plotly.graph_objs as go


# Initialize database managers
event_db_manager = EventDatabaseManager(event_db_path)

#create UtilityManager instance
event_manager = UtilityManager(event_db_manager)

#Initialize the blueprint for inspection
inspect_bp = Blueprint('inspect', __name__)

# Set up logging for the inspect blueprint
logger = logging.getLogger(__name__) 

# Define the inspect route
@inspect_bp.route('/inspect_<superevent_id>', methods=['GET', 'POST'])
def inspect(superevent_id):
    """Main inspection page for a superevent."""
    print(f"--------------------------------------------------")
    logger.info(f"--- Inspecting superevent {superevent_id} ---")
    czt_results_table = []
    veto_results_table = []
    t90_result = None
    current_category = None

    # Load config

    config_path = os.path.join(base_dir, 'config.yaml')
    with open(config_path, 'r') as file:
        config_yaml = yaml.safe_load(file)

    config = {
        'czt_time_bins': config_yaml.get('czt_time_bins', [0.064,0.256,1.024,4.096,16.384]),
        'veto_time_bins': config_yaml.get('veto_time_bins', [1.0,4.0,16.0]),
        'czt_energy_bands': config_yaml.get('czt_energy_bands', {
            '0': [20.0, 50.0],
            '1': [50.0, 100.0],
            '2': [100.0, 200.0],
            '3': [20.0, 200.0]
        }),
        'veto_energy_bands': config_yaml.get('veto_energy_bands', {
            '0': [20.0, 200.0]
        })  

    }
    flash("Warning: Failed to load configuration file", 'warning')
    logger.warning(f"Failed to load config.yaml: {config_path}")

    try:
        mdb = event_db_manager.connect()
        mdb.row_factory = sqlite3.Row
        cur = mdb.cursor()
        cur.execute("SELECT * FROM superevents WHERE super_eventid=?", (superevent_id,))
        result = cur.fetchall()

        if not result:
            raise ValueError(f"No superevent found for ID: {superevent_id}")
    
        orbit = result[0]["orbit"]
        orbit_path = result[0]["orbit_path"] if result else None
        extracted_orbit_path = orbit_path.split("/level2/", 1)[-1] if orbit_path else None
        triggertime_utc = result[0]["triggertime_isot"] if result else None
        dqr_link, orbit_info = event_manager.get_dqr_link(orbit.split('_')[0])
        if not orbit_info:
            raise ValueError("orbit_info is undefined or empty")
        logger.info(f"Fetched metadata for superevent {superevent_id}: orbit {orbit}")
        logger.debug(f"Orbit Info: {orbit_info}")  # Debug log for orbit_info

        # Ensure orbit_info is passed to the template
        event_db_manager.log_db_access(
            action=f"Fetch data for superevent {superevent_id}",
            table_accessed="superevents",
            query_type="SELECT"
        )
        print("////////////////////////////////////////////////////")
        current_category = result[0]["status"]
        print(f"Current Category: {current_category}")
        logger.debug(f"Current Category: {current_category}")  # Debug log for category
    except Exception as e:
        event_db_manager.log_db_access(
            action=f"Failed to fetch status for superevent {superevent_id}",
            table_accessed="superevents",
            query_type="SELECT",
            status="error"
        )
        flash(f"Error fetching category: {str(e)}", 'error')
        logger.error(f"[inspect] Error fetching superevent data: {e}")
        return render_template("inspect/inspect.html", superevent_id=superevent_id, orbit_info=None)
    # Log successful fetch
    t90_file_path = os.path.join(data_products_path, extracted_orbit_path, "t90results", superevent_id)
    t90_results = event_manager.parse_t90_results(superevent_id, t90_file_path)
    logger.info(f"Parsed T90 results for {superevent_id}")

    try:
        if not superevent_id.startswith('S'):
            raise ValueError("Invalid superevent_id format")

        triggertime = superevent_id.lstrip('S')
        logger.info(f"Extracted triggertime {triggertime} from {superevent_id}")

        mdb = event_db_manager.connect()
        mdb.row_factory = sqlite3.Row
        cur = mdb.cursor()

        cur.execute("SELECT * FROM czt_events WHERE triggertime=?", (triggertime,))
        czt_events = cur.fetchall()
        print(f"Fetched {len(czt_events)} CZT events for {triggertime}")
        cur.execute("SELECT * FROM veto_events WHERE triggertime=?", (triggertime,))
        veto_events = cur.fetchall()
        print(f"Fetched {len(veto_events)} Veto events for {triggertime}")
        logger.info(f"Fetched {len(czt_events)} CZT and {len(veto_events)} Veto events for {triggertime}")

        algorithm_map = {
            'N': 'N-sigma',
            'S': 'Sum Threshold',
            'T': 'TopN',
            'C': 'CumSum',
            'E': 'Energy Range'
        }

        for event in czt_events:
            event_id = event['eventid']
            time_bin = f"{float(str(event['time_bin']).strip('[]')):.3f}"
            algorithm = algorithm_map.get(event_id[1], 'Unknown')
            band_significances = event['band_significances']
            # Convert string list to Python list
            try:
                band_significances_list = eval(band_significances)
            except Exception:
                band_significances_list = [band_significances]
            print(f"band_significances_list: {band_significances_list}")
            band_ranges = config_yaml.get('czt_energy_bands', {
                0: '[20.0, 50.0]',
                1: '[50.0, 100.0]',
                2: '[100.0, 200.0]',
                3: '[20.0, 200.0]'
            })
            base_row = {
                'event_name': event_id,
                'bin_size': time_bin,
                'algorithm': algorithm,
                'show_full_row': True
            }
            for band_idx, significance in enumerate(band_significances_list):
                row = base_row.copy()
                row.update({
                    'band_no': band_ranges.get(band_idx, 'Unknown'),
                    'significance': str(significance),
                    'show_full_row': (band_idx == 0)
                })
                czt_results_table.append(row)
                base_row['show_full_row'] = False

        for event in veto_events:
            event_id_v = event['eventid']
            time_bin_v = f"{float(str(event['time_bin']).strip('[]')):.3f}"
            algorithm_v = algorithm_map.get(event_id_v[1], 'Unknown')
            band_significances = event['band_significances']
            try:
                band_significances_list = eval(band_significances)
            except Exception:
                band_significances_list = [band_significances]
            for significance in band_significances_list:
                veto_results_table.append({
                    'event_name': event_id_v,
                    'bin_size': time_bin_v,
                    'algorithm': algorithm_v,
                    'detector': 'Veto',
                    'significance': str(significance),
                    'show_full': True
                })

        logger.info(f"Processed {len(czt_results_table)} CZT and {len(veto_results_table)} Veto rows")

    except Exception as e:
        flash(f"Error fetching event data: {str(e)}", 'error')
        logger.error(f"[inspect] Error processing event data for {superevent_id}: {e}")


    # Build lightcurve directory path using obsid and orbit
    obsid = result[0]["obsid"] if "obsid" in result[0] else None
    orbit = result[0]["orbit"] if "orbit" in result[0] else None
    lc_dir = None
    lc_files = []
    if obsid and orbit:
        lc_dir = os.path.join(data_products_path, obsid, 'czti', 'orbit', str(orbit), 'lcs')
        if os.path.isdir(lc_dir):
            lc_files = [f for f in os.listdir(lc_dir) if f.endswith('.lc')]


    print("--------------------------------------------------")
    return render_template("inspect/inspect.html",
        superevent_id=superevent_id,
        extracted_orbit_path=extracted_orbit_path,
        matched_files=event_manager.get_files(superevent_id),
        current_category=current_category,
        czt_results_table=czt_results_table,
        veto_results_table=veto_results_table,
        t90_results=t90_results,
        dqr_link=dqr_link,
        orbit_info=orbit_info,
        config=config,
        lc_files=lc_files,
        lc_dir=lc_dir,
        triggertime_utc=triggertime_utc,
    )


@inspect_bp.route('/inspect/<superevent_id>/update_category', methods=['POST'])
def update_category(superevent_id):
    """Handle category update form submission."""
    print("==============================Entered update_category==============================")
        
    try:
        category = request.form.get('tag')
        success = event_manager.update_category(superevent_id, category)
        if success:
            return jsonify({'status': 'success', 'new_category': category})
        else:
            return jsonify({'status': 'fail'}), 500
    except Exception as e:
        return jsonify({'status': 'error', 'message': str(e)}), 500

# //TODO  fix download functionality
@inspect_bp.route('/download_gcn/<grb_name>')
def download_gcn(grb_name):
    """Download GCN draft as a text file."""
    try:
        # For now, we'll create a basic GCN content since we don't have session storage
        # In a production environment, you'd want to store this in a session or database
        gcn_content = f"""GRB {grb_name[-7:]}: AstroSat CZTI detection

This is a placeholder GCN draft for {grb_name}.

To download the actual generated content, you need to:
1. Fill out the GCN form
2. Generate the GCN content
3. Use the copy button to copy the content
4. Save it manually

Note: The download functionality needs session storage or database persistence
to work properly with the generated content.

CZTI is built by a TIFR-led consortium of institutes across India, including VSSC, URSC, IUCAA, SAC, and PRL. The Indian Space Research Organisation funded, managed, and facilitated the project.

CZTI GRB detections are reported regularly on the payload site at:
http://astrosat.iucaa.in/czti/?q=grb"""
        
        return Response(
            gcn_content,
            mimetype="text/plain",
            headers={"Content-disposition": f"attachment; filename={grb_name}_gcn_draft.txt"}
        )
    except Exception as e:
        logger.error(f"Error downloading GCN: {e}")
        return jsonify({'error': str(e)}), 500


@inspect_bp.route('/inspect/<superevent_id>/run_t90', methods=['POST'])
def run_t90(superevent_id):
    """Run T90 analysis with selected interval from frontend."""
    # print(f"Received interval for T90 analysis: tstart={tstart}, tstop={tstop}")
    # # ...existing code to run T90 analysis with tstart and tstop...
    # return jsonify({'message': f'T90 analysis run with interval tstart={tstart}, tstop={tstop}'})
    # Get form data from AJAX POST
    print(f"-----------------------------Entered run_t90----------------------------")
   

    data = request.get_json()
    tstart = data.get('tstart')
    tstop = data.get('tstop')
    detector = data.get('detector')
    bin_size = data.get('bin_size')
    energy_band = data.get('energy_band')
    pre = data.get('pre')
    post = data.get('post')
    exclude_quads = data.get('exclude_quads')
    interval = data.get('interval')
    n_runs = data.get('n_runs')
    quads = data.get('quads')
    extracted_orbit_path = data.get('extracted_orbit_path')
    obsid = None
    orbit = None
    is_veto = "--veto" if detector == "Veto" else ""
    if extracted_orbit_path:
        # extracted_orbit_path format: "20240726_C09_004T04_9000006346_level2/czti/orbit/47750"
        parts = extracted_orbit_path.split('/')
        if len(parts) >= 4:
            obsid = parts[0]  # "20240726_C09_004T04_9000006346_level2"
            orbit = str(parts[-1])  # "47750"
        print(f"Extracted from path: obsid={obsid}, orbit={orbit}")
     
    print(f"Received T90 analysis parameters:")
    
    def safe_float(val, default=0.0):
        try:
            return float(val) if val else default
        except (TypeError, ValueError):
            return default

    def safe_int(val, default=0):
        try:
            return int(val) if val else default
        except (TypeError, ValueError):
            return default

    # Convert string values to proper types
    interval = safe_float(interval)  
    tstart = safe_float(tstart)
    tstop = safe_float(tstop)
    bin_size = safe_float(bin_size)
    energy_band = safe_int(energy_band, 3)
    #to get the proper background we multiply the pre and post with bin_size
    pre = safe_float(pre, interval) * bin_size
    post = safe_float(post, interval) * bin_size
    n_runs = safe_int(n_runs, 1000)
    vetoband = int(0)

    # Debug: Log the received bin_size
    print(f"DEBUG - Received bin_size from JSON: {data.get('bin_size')} (converted to float: {bin_size})")

    # Convert exclude_quads to a list of integers if it's a string
    if isinstance(exclude_quads, str):
        exclude_quads = [int(q.strip()) for q in exclude_quads.replace('[','').replace(']','').split(',') if q.strip().isdigit()]
    elif isinstance(exclude_quads, (float, int)):
        exclude_quads = [int(exclude_quads)]
    elif exclude_quads is None:
        exclude_quads = []# Assuming exclude_quads is a float value


    print(f"tstart={tstart}, tstop={tstop}, detector={detector}, bin_size={bin_size}, energy_band={energy_band}, pre={pre}, post={post}, exclude_quads={exclude_quads}, interval={interval}, n_runs={n_runs}, quads={quads}, extracted_orbit_path={extracted_orbit_path}")
                

    if is_veto:
        lc_dir = os.path.join(data_products_path, obsid, 'czti', 'orbit', orbit, 'lcs', f'{orbit}_veto_{bin_size}_{vetoband}')
    else:
        lc_dir = os.path.join(data_products_path, obsid, 'czti', 'orbit', orbit, 'lcs', f'{orbit}_{bin_size}_{energy_band}')

    t90_dir = os.path.join(data_products_path, obsid, 'czti', 'orbit', orbit, 't90results', superevent_id, 'manual_t90')
    if not os.path.exists(t90_dir):
        os.makedirs(t90_dir, exist_ok=True)

    
    if is_veto:
        output_dir = str(os.path.join(t90_dir, f't90_{orbit}_{bin_size}_veto'))
    else:
        output_dir = str(os.path.join(t90_dir, f't90_{orbit}_{bin_size}_czt'))
    print(f"Output directory for T90 results: {output_dir}")
    # output_dir = str(os.path.join(data_products_path, obsid, 'czti', 'orbit', orbit))
    #call_t90_stats(self, triggertime, tbin, czt_eband, veto_eband, pre_interval, post_interval, gstart, gstop, is_veto, n_runs, dir, output_dir, filename_string, exclude):
    interfacet90_obj = T90(superevent_id, config=None)
    #printing the data type of all the parameters
    
    print(f"Data types: tstart={type(tstart)}, tstop={type(tstop)}, bin_size={type(bin_size)}, energy_band={type(energy_band)}, pre={type(pre)}, post={type(post)}, n_runs={type(n_runs)}, lc_dir={type(lc_dir)}, output_dir={type(output_dir)}")
    print(f"exclude_quads={type(exclude_quads)} = {exclude_quads}")
    # def t90_stats(self, lc, pre, post, outfile, tmin, tmax, triggertime, tstart, tstop, n_runs, exclude_quads, no_recenter)
    try:
        result = interfacet90_obj.t90_stats(
            lc = lc_dir,  # Assuming data_products_path is the working directory
            pre = pre,
            post = post,
            outfile = output_dir,
            tmin=None,
            tmax=None,
            triggertime = float(superevent_id.lstrip('S')),
            tstart = tstart,
            tstop = tstop,
            n_runs = n_runs,
            exclude_quads = exclude_quads,
            no_recenter = False # Assuming no recentering for manual T90
            
        )
    except Exception as e:
        logger.error(f"Error setting T90 parameters: {e}")
        return jsonify({'error': str(e)}), 500

    # Return the result from t90_stats (if any)
    return jsonify({'message': 'T90 analysis run with all parameters received.'})

# # Load config for energy bands
# def load_config():
#     config_path = os.path.join(os.path.dirname(__file__), '..', 'blind_search', 'config.yaml')
#     with open(config_path, 'r') as f:
#         return yaml.safe_load(f)

@inspect_bp.route('/get_t90_results/<superevent_id>')
def get_t90_results_for_gcn(superevent_id):
    """Get T90 results for GCN form selection."""
    print(f"-----------------------------Entered get_t90_results_for_gcn----------------------------")
    try:
        # Get orbit path for the superevent
        mdb = event_db_manager.connect()
        mdb.row_factory = sqlite3.Row
        cur = mdb.cursor()
        cur.execute("SELECT * FROM superevents WHERE super_eventid=?", (superevent_id,))
        result = cur.fetchall()
        
        if not result:
            return jsonify({'error': 'Superevent not found'}), 404
            
        orbit_path = result[0]["orbit_path"]
        extracted_orbit_path = orbit_path.split("/level2/", 1)[-1] if orbit_path else None
        
        if not extracted_orbit_path:
            return jsonify({'error': 'No orbit path found'}), 404
        
        # Get regular T90 results
        t90_file_path = os.path.join(data_products_path, extracted_orbit_path, "t90results", superevent_id)
        print(f"Regular T90 file path: {t90_file_path}")
        regular_results = event_manager.parse_t90_results(superevent_id, t90_file_path)
        print(f"Regular T90 results for {superevent_id}: {regular_results}")
        # Get manual T90 results
        manual_t90_file_path = os.path.join(data_products_path, extracted_orbit_path, "t90results", superevent_id, "manual_t90")
        manual_results = event_manager.parse_t90_results(superevent_id, manual_t90_file_path)
        print(f"Manual T90 results for {superevent_id}: {manual_results}")

        # New format: results by detector, each with regular/manual, include all fields from parse_t90_results
        formatted_results = {
            'czt': [],
            'veto': []
        }
        def add_result_full(detector, result, source):
            # Add a 'source' field to distinguish regular/manual
            result_with_source = dict(result)
            result_with_source['source'] = source[0].upper()
            formatted_results[detector.lower()].append(result_with_source)
        # Add regular results
        for result in regular_results:
            detector = result['detector'].lower()
            if detector in formatted_results:
                add_result_full(detector, result, 'Regular')
        # Add manual results
        for result in manual_results:
            detector = result['detector'].lower()
            if detector in formatted_results:
                add_result_full(detector, result, 'Manual')
        print(f"Formatted T90 results for GCN (all fields): {formatted_results['czt']}, \n \n {formatted_results['veto']}")
        print("-----------------------------Exiting get_t90_results_for_gcn----------------------------")
        return render_template("inspect/gcn_form_content.html", 
                             t90_results=formatted_results, 
                             superevent_id=superevent_id)
    except Exception as e:
        logger.error(f"Error fetching T90 results for GCN: {e}")
        return jsonify({'error': str(e)}), 500


@inspect_bp.route('/generate_gcn', methods=['POST'])
def generate_gcn():
    """Handle GCN form submission and generate GCN draft using GCNGenerator class."""
    print("-----------------------------Entered generate_gcn----------------------------")
    try:
        # Log that the route was called
        logger.info("GCN generation route called")
        
        # Extract form data
        form_data = {
            'processor_name': request.form.get('processor_name'),
            'grb_name': request.form.get('grb_name'),
            'superevent_id': request.form.get('superevent_id'),
            'instrument_detected': request.form.get('instrument_detected'),
            't90_instrument': request.form.get('t90_instrument'),
            'ml_pipeline': request.form.get('ml_pipeline'),
            'grb_coinsidence': request.form.get('grb_coinsidence'),
            'notice_type': request.form.get('notice_type'),
            'grb_peaks': request.form.get('grb_peaks'),
            'grb_comptons': request.form.get('grb_comptons'),
            'grb_characteristics': request.form.get('grb_characteristics')

        }
        
        # Extract T90 results data (all fields for selected result)
        t90_data = {}
        
        # Log all form data for debugging
        print("All form data received:")
        for key, value in request.form.items():
            print(f"  {key}: {value}")

        print("t90_instrument:", form_data['t90_instrument'])
        detector_for_t90 = []
        #this is a mapping of instrument IDs to their names
        if form_data['t90_instrument']=='1':
            print("T90 instrument is CZT")
            detector_for_t90.append('czt')
        elif form_data['t90_instrument']=='2':
            print("T90 instrument is VETO")
            detector_for_t90.append('veto') 
        elif form_data['t90_instrument']=='3':
            print("T90 instrument is [CZT, VETO]")
            detector_for_t90.extend(['czt','veto'])
        print("Detectors for T90:", detector_for_t90)

        # Handle both dropdown selections and hidden fields
        for detector in detector_for_t90:
            # Check for all fields with this detector prefix
            detector_fields = {k[len(detector)+1:]: v for k, v in request.form.items() if k.startswith(detector + '_')}
            
            # If no fields found, check if user selected from dropdown
            if not detector_fields:
                dropdown_value = request.form.get(f'{detector}_t90_result')
                if dropdown_value and dropdown_value.strip():
                    print(f"No hidden fields for {detector}, but dropdown selection: {dropdown_value}")
                    detector_fields = {'t90_result': dropdown_value}
            
            if detector_fields:
                print(f"Found {detector} fields: {detector_fields}")
                t90_data[detector] = detector_fields
        
        print(f"Final t90_data: {t90_data}")
        form_data['t90_data'] = t90_data
        
        # Get dynamic instrument details
        instrument_details = []
        coinsidence_count = int(form_data['grb_coinsidence']) if form_data['grb_coinsidence'] else 0
        for i in range(1, coinsidence_count + 1):
            detail = request.form.get(f'instrument_detail_{i}')
            if detail:
                instrument_details.append(detail)
        
        form_data['instrument_details'] = instrument_details
        
        # Log the received data
        logger.info(f"\nReceived GCN form data: {form_data}")
        
        # Use GCNGenerator class to generate the GCN
        gcn_generator = GCNGenerator(form_data)
        response = gcn_generator.generate_gcn_response()
        
        # Log the response
        logger.info(f"\nGCN generation response: {response}")
        # print(f"Generated GCN response: {response}")
        return jsonify(response)
        
    except Exception as e:
        logger.error(f"Error processing GCN form: {e}")
        return jsonify({
            'success': False,
            'error': str(e)
        }), 500


@inspect_bp.route('/serve_file_t90/<superevent_id>/<filename>/<path:extracted_orbit_path>')
def t90_pdf_file(superevent_id, filename, extracted_orbit_path):
    """Serve T90 result files."""
    print("----------------------------Entered t90_pdf_file----------------------------")
    # #FIXME - Have to change the path_to_orbit_file the the dir where the data is stored
    # path_to_orbit_file = os.path.join(base_dir, 'data', 'local_level2',extracted_orbit_path)
    # event_dir = os.path.join(path_to_orbit_file, "events", super_eventid)
    flag_manual = request.args.get('flag_manual', 'false').lower() == 'true'
    print("Filepath:", filename)
    print(f"xyab flag_manual={flag_manual} Serving T90 file: {filename} for superevent {superevent_id} from {extracted_orbit_path}")
    if flag_manual == True:
        # For manual T90 results, the path is different
        event_dir = os.path.join(
            data_products_path,
            extracted_orbit_path,
            "t90results",
            superevent_id,
            "manual_t90"
        )
    else:
        event_dir = os.path.join(
            data_products_path,
            extracted_orbit_path,
            "t90results",
            superevent_id
        )
    print("event dir :: ", event_dir)
    file_path = os.path.join(event_dir, filename)
    if not os.path.isdir(event_dir):
        logger.error(f"Directory does not exist: {event_dir}")
        return jsonify({'error': f"Directory does not exist: {event_dir}"}), 404
    if not os.path.isfile(file_path):
        logger.error(f"File not found: {file_path}")
        return jsonify({'error': f"File not found: {file_path}"}), 404
    return send_from_directory(event_dir, filename)
    

@inspect_bp.route('/inspect/<superevent_id>/plot', methods=['POST'])
def generate_plot(superevent_id):
    """Generate lightcurve plot JSON based on form data or JSON data."""
    print("---------------------------------Entered plot----------------------------")
    try:
        # Check if the request contains JSON data
        if request.is_json:
            data = request. get_json()
            detector = data.get('detector')
            bin_size = data.get('bin_size')
            energy_band = data.get('energy_band')
            quadrants = data.get('quadrants', [])
        else:
            # Fallback to form data
            detector = request.form.get('detector')
            bin_size = request.form.get('bin_size')
            energy_band = request.form.get('energy_band')
            quadrants = request.form.getlist('quadrant')  # Get list of selected quadrants

        print("json data:", request.get_json())
        print("The received values are: detector: {}, bin_size: {}, energy_band: {}, quadrants: {}".format(detector, bin_size, energy_band, quadrants))

        # Fetch orbit information from the database
        mdb = event_db_manager.connect()
        mdb.row_factory = sqlite3.Row
        cur = mdb.cursor()
        cur.execute("SELECT * FROM superevents WHERE super_eventid=?", (superevent_id,))
        result = cur.fetchall()
        orbit = result[0]["orbit"]
        orbit_path = result[0]["orbit_path"] if result else None
        # Extracted orbit path
        extracted_orbit_path = orbit_path.split("/level2/", 1)[-1] if orbit_path else None

        fig = event_manager.generate_lc_plot(detector, bin_size, energy_band, orbit, extracted_orbit_path, quadrants, superevent_id)
        return jsonify(json.loads(json.dumps(fig, cls=PlotlyJSONEncoder)))

    except Exception as e:
        return jsonify({'error': str(e)}), 500


@inspect_bp.route('/inspect/<superevent_id>/plot_from_file', methods=['GET'])
def generate_plot_from_file(superevent_id):
    """Generate lightcurve plot JSON based on the file name."""
    print("---------------------------------Entered plot_from_file----------------------------")
    try:
        file_name = request.args.get('file_name')
        if not file_name:
            raise ValueError("File name is required.")

        fig = event_manager.generate_plot_from_file(superevent_id, file_name)
        return jsonify(json.loads(json.dumps(fig, cls=PlotlyJSONEncoder)))

    except Exception as e:
        return jsonify({'error': str(e)}), 500


@inspect_bp.route('/inspect/get_lightcurve_data')
def get_lightcurve_data():
    """Serve lightcurve data as Plotly plot for the selected .lc file."""
    lc_file = request.args.get('lc_file')
    lc_dir = request.args.get('lc_dir')
    # Use lc_dir from config or default if not provided
    if not lc_file:
        return jsonify({'error': 'No lightcurve file specified.'}), 400
    # Try to get lc_dir from request or fallback to default
    lc_dir = lc_dir or request.args.get('lc_dir')
    if not lc_dir:
        # fallback: try to reconstruct from base_dir
        base_dir = os.path.dirname(os.path.abspath(__file__))
        lc_dir = os.path.join(data_products_path)
    lc_path = os.path.join(lc_dir, lc_file)
    try:
        data = fits.getdata(lc_path)
        time = data['time']
        rate = data['rate']
        fig = go.Figure()
        fig.add_trace(go.Scatter(x=time, y=rate, mode='lines', name='Rate'))
        fig.update_layout(title=f'Lightcurve: {lc_file}', xaxis_title='Time', yaxis_title='Rate')
        plot_json = fig.to_plotly_json()
        return jsonify({'plot': plot_json})
    except Exception as e:
        return jsonify({'error': str(e)})

    # Handle T90 calculation POST (AJAX)
    if request.method == 'POST' and request.is_json:
        data = request.get_json()
        tstart = float(data.get('tstart'))
        tstop = float(data.get('tstop'))
        lc_file = data.get('lc_file')
        try:
            triggertime = result[0]["triggertime"] if "triggertime" in result[0] else None
            t90_config = config if 'config' in locals() else {}
            t90_obj = T90(triggertime, t90_config)
            # Use selected lc_file
            lc_path = os.path.join(lc_dir, lc_file) if lc_file and lc_dir else event_manager.get_lightcurve_path(superevent_id)
            pre, post = 20, 20
            outfile = None
            tmin, tmax = None, None
            n_runs = 100
            exclude_quads = []
            no_recenter = False
            t90_result = t90_obj.t90_stats(lc_path, pre, post, outfile, tmin, tmax, triggertime, tstart, tstop, n_runs, exclude_quads, no_recenter)
            return jsonify({'result': str(t90_result)})
        except Exception as e:
            logger.error(f"T90 calculation error: {e}")
            return jsonify({'error': str(e)}), 500


@inspect_bp.route('/inspect/<superevent_id>/t90_lightcurve', methods=['POST'])
def t90_lightcurve(superevent_id):
    """Return time and rate arrays for T90 lightcurve plot (for frontend interval selection)."""
    print(f"-----------------------------Entered t90_lightcurve----------------------------")
    def safe_float(value, default):
        try:
            if value in [None, '', 'None']:
                return default
            else:
                return float(value)
        except (TypeError, ValueError):
            return default
    def safe_int(val, default=3):
        try:
            return int(val) if val not in [None, '', 'None'] else default
        except (TypeError, ValueError):
            return default

    interval = safe_float(request.form.get('interval'), None)
    detector = request.form.get('detector', 'CZT')
    bin_size = safe_float(request.form.get('bin_size'), None)
    custom_bin_size = safe_float(request.form.get('custom_bin_size'), None)
    energy_band = safe_int(request.form.get('energy_band'), 3)
    
    if custom_bin_size not in [None, '', 'None'] and custom_bin_size > 0:
        print("entered the condition for custom bin size")
        bin_size = custom_bin_size
    # Debug: Log the received bin_size
    print("Custom bin size:", custom_bin_size)
    print(f"DEBUG - Received bin_size from form: {request.form.get('bin_size')} (converted to: {bin_size})")
    obsname = request.form.get('obsname')
    obsid = obsname.split('_level2')[0] + '_level2' if obsname else None
    orbit_number = obsname.split("level2_")[-1] if obsname else None
    triggertime = float(superevent_id.lstrip('S'))
    # pre = request.form.get('pre', interval)
    pre = safe_float(request.form.get('pre'), interval)
    post = safe_float(request.form.get('post'), interval)


    vetoband = 0
    exclude_quads = request.form.get('exclude_quads', '')
    all_quads = [0, 1, 2, 3]
    excluded = [int(q.strip()) for q in exclude_quads.split(',') if q.strip().isdigit()]
    quads = [q for q in all_quads if q not in excluded]
    print(f"the values needed for the tmin :: {triggertime}, {pre}, {bin_size}")
    tmin = triggertime - (pre*bin_size)
    tmax = triggertime + (post*bin_size)
    extracted_orbit_path = request.form.get('extracted_orbit_path')
    is_veto = "--veto" if detector == "Veto" else ""
    if extracted_orbit_path:
        # extracted_orbit_path format: "20240726_C09_004T04_9000006346_level2/czti/orbit/47750"
        parts = extracted_orbit_path.split('/')
        if len(parts) >= 4:
            obsid = parts[0]  # "20240726_C09_004T04_9000006346_level2"
            orbit = str(parts[-1])  # "47750"
        print(f"Extracted from path: obsid={obsid}, orbit={orbit}")
     
    # lc_dir = os.path.join(data_products_path, obsid, 'czti', 'orbit', str(orbit_number),'lcs')
    if is_veto:
        lc_file = os.path.join(data_products_path, obsid, 'czti', 'orbit', orbit, 'lcs', f'{orbit}_veto_{bin_size}_{vetoband}')
    else:
        lc_file = os.path.join(data_products_path, obsid, 'czti', 'orbit', orbit, 'lcs', f'{orbit}_{bin_size}_{energy_band}')

    output_dir = os.path.join(data_products_path, obsid, 'czti', 'orbit', str(orbit_number))    
    # Build lc file path
    # lc_file = os.path.join(lc_dir, f"{orbit_number}_{bin_size}_{energy_band}")
 
    print(f"Extracted orbit path :: ",request.form.get('extracted_orbit_path'))
    print(f"Generating T90 lightcurve for {superevent_id} with parameters: "
          f"detector={detector}, bin_size={bin_size}, energy_band={energy_band}, "
          f"pre={pre}, post={post}, tmin={tmin}, tmax={tmax}, quads={quads}")
    t90_obj = T90(triggertime, config=None)
    time, rate = t90_obj.get_total_data(lc_file, quads, tmin, tmax)
    print("------------------------------Exiting t90_lightcurve----------------------------")
    return jsonify({
        'time': time.tolist() if hasattr(time, 'tolist') else list(time),
        'rate': rate.tolist() if hasattr(rate, 'tolist') else list(rate),
        'triggertime': triggertime
    })

    #for testing i want to return dummy data
    # time = np.arange(tmin, tmax, bin_size)
    # rate = np.random.rand(len(time)) * 100  # Random rates for testing
    # return jsonify({
    #     'time': time.tolist(),
    #     'rate': rate.tolist(),
    #     'triggertime': triggertime
    # })

@inspect_bp.route('/inspect/<superevent_id>/manual_t90_results', methods=['GET'])
def get_manual_t90_results(superevent_id):
    print(f"-----------------------------Entered manual_t90_results----------------------------")
    """Fetch manual T90 results for the given superevent."""
    extracted_orbit_path = request.args.get('extracted_orbit_path')
    manual_t90_file_path = os.path.join(data_products_path, extracted_orbit_path, "t90results", superevent_id, "manual_t90")
    t90_manual_results = event_manager.parse_t90_results(superevent_id, manual_t90_file_path)

    # Convert any float('nan') to None for JSON serialization
    def nan_to_none(val):
        if isinstance(val, float) and (np.isnan(val) or str(val) == 'nan'):
            return None
        return val
    def clean_result(result):
        for key in ['t90', 'bg_rate', 'peak_rate', 'total_counts']:
            if key in result and isinstance(result[key], dict):
                for subkey in ['value', 'error_plus', 'error_minus']:
                    if subkey in result[key]:
                        result[key][subkey] = nan_to_none(result[key][subkey])
        return result
    t90_manual_results = [clean_result(r) for r in t90_manual_results]
    return jsonify({'t90_manual_results': t90_manual_results})





