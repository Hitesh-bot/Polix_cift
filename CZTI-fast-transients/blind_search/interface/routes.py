# sandesh/routes.py
from flask import render_template, request, redirect, url_for, flash, session, send_from_directory,jsonify, Response
import sqlite3
from .utility_manager import UtilityManager
from .config import base_dir
from .astrosat_time import astrosat_to_isot, isot_to_astrosat
from .database import EventDatabaseManager
from .config import external_coinsidence_database_path, base_dir, data_products_path, event_db_path, auth_db_path, orbit_info_path

event_db_manager = EventDatabaseManager(event_db_path)
from .utility_manager import UtilityManager
from .database import external_coinsidence_manager
import os, glob
import numpy as np
import pandas as pd
from .auth import auth
from .admin import admin_bp
import subprocess
import csv
from astropy.io import fits
import plotly.graph_objs as go
import yaml  # Add this import to handle the config.yaml file
import json
import sys
from datetime import datetime, timedelta
from plotly.utils import PlotlyJSONEncoder

BLIND_SEARCH_DIR =  os.path.dirname(os.path.abspath(__file__))


def _blind_search_path(*filename):
    return os.path.join(BLIND_SEARCH_DIR, *filename)



def configure_routes(app, auth_db_manager, event_db_manager):
    """Configure all Flask routes for the application.
    
    Args:
        app (Flask): The Flask application instance
        auth_db_manager: Database manager for authentication
        event_db_manager: Database manager for event data
        
    Note:
        This function defines all route handlers for the application
    """
    
    event_manager = UtilityManager(event_db_manager)

    def _load_lightcurve_config() -> dict:
        try:
            with open(_blind_search_path('config.yaml'), 'r') as f:
                cfg = yaml.safe_load(f) or {}
        except Exception:
            cfg = {}
        return {
            'czt_time_bins': cfg.get('czt_time_bins', [0.064, 0.256, 1.024, 4.096, 16.384]),
            'veto_time_bins': cfg.get('veto_time_bins', [1.0, 4.0, 16.0]),
            'czt_energy_bands': cfg.get('czt_energy_bands', {
                '0': [20.0, 50.0],
                '1': [50.0, 100.0],
                '2': [100.0, 200.0],
                '3': [20.0, 200.0],
            }),
            'veto_energy_bands': cfg.get('veto_energy_bands', {
                '0': [100.0, 500.0],
            }),
        }

    def _lookup_obsid_for_orbit(orbit_value: str) -> tuple[str, str]:
        normalized = (orbit_value or "").strip()
        if not normalized:
            raise ValueError("Orbit is required for lightcurve plotting")
        normalized = normalized.replace("_V1.0", "")
        try:
            with open(orbit_info_path, 'r') as csvfile:
                reader = csv.DictReader(csvfile)
                for row in reader:
                    obsname = (row.get('obsname') or '').strip()
                    if not obsname:
                        continue
                    try:
                        obsid_base, orbit_segment = obsname.rsplit('_', 1)
                    except ValueError:
                        continue
                    orbit_clean = orbit_segment.replace("_V1.0", "")
                    if orbit_clean == normalized:
                        return obsid_base, orbit_clean
        except FileNotFoundError:
            raise RuntimeError(f"orbitinfo.csv not found at {orbit_info_path}")

        raise ValueError(f"Orbit {normalized} not found in orbit info")

    def _trigger_form_defaults():
        defaults = {
            "outname": "",
            "timeformat": "iso",
            "triggertime_isot": "",
            "astrosat_seconds": "",
            "ra": "",
            "dec": "",
            "nature": "GRB",
            "limits": "no",
            "skymap": "",
            "selected_lightcurve_astro": "",
            "selected_lightcurve_iso": "",
        }

        try:
            triggered_yaml_path = _blind_search_path("triggered.yaml")
            if os.path.exists(triggered_yaml_path):
                with open(triggered_yaml_path, "r") as f:
                    existing = yaml.safe_load(f) or {}
                defaults["triggertime_isot"] = str(existing.get("triggertime", "") or "")
                defaults["ra"] = "" if existing.get("ra") in (None, "") else str(existing.get("ra"))
                defaults["dec"] = "" if existing.get("dec") in (None, "") else str(existing.get("dec"))
                defaults["nature"] = existing.get("nature", defaults["nature"]) or defaults["nature"]
                defaults["limits"] = existing.get("limits", defaults["limits"]) or defaults["limits"]
                defaults["skymap"] = existing.get("skymap", defaults["skymap"]) or defaults["skymap"]
        except Exception:
            pass

        return defaults

    def _resolve_trigger_time(form_data):
        time_format = (form_data.get("timeformat") or "iso").strip().lower()
        if time_format == "lightcurve":
            astro_seconds = (form_data.get("selected_lightcurve_astro") or "").strip()
            if not astro_seconds:
                raise ValueError("Select a point on the lightcurve to set the trigger time")
            return astrosat_to_isot(astro_seconds)

        if time_format == "astrosat":
            astro_seconds = (form_data.get("astrosat_seconds") or "").strip()
            if not astro_seconds:
                raise ValueError("AstroSat seconds are required when using AstroSat format")
            return astrosat_to_isot(astro_seconds)

        triggertime = (form_data.get("triggertime_isot") or "").strip()
        if not triggertime:
            tdate = (form_data.get("tdate") or "").strip()
            ttime = (form_data.get("ttime") or "").strip()
            if tdate and ttime:
                triggertime = f"{tdate}T{ttime}"

        if not triggertime:
            raise ValueError("Trigger time is required")

        return triggertime.replace(" ", "T")

    def _optional_float(value, label):
        stripped = (value or "").strip()
        if not stripped:
            return None
        try:
            return float(stripped)
        except ValueError:
            raise ValueError(f"{label} must be numeric")

    def _write_triggered_yaml(payload: dict) -> None:
        try:
            with open(_blind_search_path("triggered.yaml"), "w") as f:
                yaml.safe_dump(payload, f, sort_keys=False)
        except Exception as exc:
            raise RuntimeError(f"Unable to write triggered.yaml: {exc}")

    @app.route('/triggeredsearch', methods=['POST', 'GET'])
    def trighome():
        """Simplified triggered search form that shells out to OrbitHandler."""

        defaults = _trigger_form_defaults()
        plot_config = _load_lightcurve_config()
        if request.method == 'POST':
            for key in defaults:
                defaults[key] = request.form.get(key, defaults[key])

            try:
                triggertime_isot = _resolve_trigger_time(request.form)
                defaults['triggertime_isot'] = triggertime_isot

                ra_deg = _optional_float(request.form.get('ra'), 'RA')
                dec_deg = _optional_float(request.form.get('dec'), 'Dec')
                nature = (request.form.get('nature') or 'GRB').strip() or 'GRB'
                limits_choice = (request.form.get('limits') or 'no').strip().lower() or 'no'
                skymap = (request.form.get('skymap') or '').strip()

                yaml_payload = {
                    "triggertime": triggertime_isot,
                    "ra": ra_deg,
                    "dec": dec_deg,
                    "nature": nature,
                    "limits": limits_choice,
                    "skymap": skymap,
                }
                _write_triggered_yaml(yaml_payload)
                orbit_handler_path = _blind_search_path("OrbitHandler.py")
                print(f"The command being executed is :: python3 {orbit_handler_path} --triggertime {triggertime_isot}")
                cmd = ['python3', orbit_handler_path, '--triggertime', triggertime_isot]
                process = subprocess.Popen(cmd, cwd=BLIND_SEARCH_DIR)
                flash(
                    f"Triggered search started (PID {process.pid}) via OrbitHandler.",
                    'success'
                )
                return redirect(url_for('trighome'))
            except Exception as exc:
                flash(str(exc), 'error')

        return render_template('triggeredsearchhomepage.html', defaults=defaults, plot_config=plot_config)

    @app.route('/triggeredsearch/lightcurve/plot', methods=['POST'])
    def plot_triggered_lightcurve():
        try:
            payload = request.get_json(force=True) or {}
        except Exception:
            return jsonify({'error': 'Invalid request payload'}), 400

        orbit_value = (payload.get('orbit') or '').strip()
        detector = (payload.get('detector') or 'CZT').strip().upper()
        bin_size = (payload.get('bin_size') or '').strip()
        custom_bin = (payload.get('custom_bin_size') or '').strip()
        energy_band = (payload.get('energy_band') or '').strip()
        quadrants = payload.get('quadrants') or []

        if not orbit_value:
            return jsonify({'error': 'Orbit is required'}), 400
        if not energy_band:
            return jsonify({'error': 'Energy band is required'}), 400
        if not quadrants:
            return jsonify({'error': 'Select at least one quadrant'}), 400

        try:
            obsid_base, orbit_segment = _lookup_obsid_for_orbit(orbit_value)
        except Exception as exc:
            return jsonify({'error': str(exc)}), 400

        chosen_bin = custom_bin if bin_size == 'other' and custom_bin else bin_size
        if not chosen_bin:
            return jsonify({'error': 'Bin size is required'}), 400

        try:
            quad_clean = [int(q) for q in quadrants]
        except ValueError:
            return jsonify({'error': 'Quadrants must be integers'}), 400

        extracted_orbit_path = os.path.join(obsid_base, 'czti', 'orbit', orbit_segment)
        try:
            fig = event_manager.generate_lc_plot(
                detector,
                chosen_bin,
                energy_band,
                orbit_segment,
                extracted_orbit_path,
                quad_clean,
                superevent_id=None,
            )
        except Exception as exc:
            return jsonify({'error': str(exc)}), 500

        return jsonify(json.loads(json.dumps(fig, cls=PlotlyJSONEncoder)))

    @app.route('/triggeredsearch/lightcurve/convert', methods=['POST'])
    def convert_lightcurve_time():
        try:
            payload = request.get_json(force=True) or {}
        except Exception:
            return jsonify({'error': 'Invalid request payload'}), 400

        astro_value = (str(payload.get('astrosat_seconds', '')).strip())
        if not astro_value:
            return jsonify({'error': 'AstroSat seconds are required'}), 400

        try:
            iso_value = astrosat_to_isot(astro_value)
        except Exception as exc:
            return jsonify({'error': f"Unable to convert AstroSat seconds: {exc}"}), 400

        return jsonify({'astrosat_seconds': astro_value, 'iso': iso_value})

    @app.route('/')
    @app.route('/home', methods=['POST', 'GET'])
    def home():
        """Handles the home page where users can select date range, event type, and custom ranges."""
        
        if request.method == 'POST':
            action = request.form.get("action")

            # Handle Scan Super Events
            if action == "Submit":
                try:
                    # Check if a custom range is selected
                    custom_range = request.form.get("custom_range")
                    if custom_range and custom_range != "custom":
                        # Calculate start and end dates based on the selected range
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
                            start_date = None

                        if start_date:
                                sdate_astrosat = isot_to_astrosat(start_date.strftime("%Y-%m-%dT%H:%M:%S"))
                                edate_astrosat = isot_to_astrosat(end_date.strftime("%Y-%m-%dT%H:%M:%S"))

                                #send a dataframe rather than individual values
                                print("The start date is :: ",start_date
                                      ," the end date is :: ",end_date)
                                superevent_values = {
                                    "iso_start": start_date.strftime("%Y-%m-%dT%H:%M:%S"),
                                    "iso_end": end_date.strftime("%Y-%m-%dT%H:%M:%S"),
                                    "sdate": sdate_astrosat,
                                    "edate": edate_astrosat,
                                    "evttype": request.form["evttype"]
                                }

                                return redirect(url_for('scan_superevents', 
                                    iso_start=superevent_values["iso_start"],
                                    iso_end=superevent_values["iso_end"],
                                    sdate=superevent_values["sdate"],
                                    edate=superevent_values["edate"],
                                    evttype=superevent_values["evttype"]
                                ))
                    else:
                        superevent_values = {
                            "iso_start": request.form["startdate"] + "T00:00:00",
                            "iso_end": request.form["enddate"] + "T23:59:59",
                            "sdate": isot_to_astrosat(request.form["startdate"] + "T00:00:00"),
                            "edate": isot_to_astrosat(request.form["enddate"] + "T23:59:59"),
                            "evttype": request.form["evttype"]
                        }
                        print(superevent_values)
                        # Handle custom date range input
                        return redirect(url_for('scan_superevents', 
                            iso_start=superevent_values["iso_start"],
                            iso_end=superevent_values["iso_end"],
                            sdate=superevent_values["sdate"],
                            edate=superevent_values["edate"],
                            evttype=superevent_values["evttype"]
                        ))
                except KeyError:
                    return "Error: Missing form fields in GRB Search", 400

        return render_template('homepage.html')

    @app.route('/all_superevents')
    def all_superevents():
        """Display all superevents in the database, no filters."""
        try:
            mdb = event_db_manager.connect()
            mdb.row_factory = sqlite3.Row
            cur = mdb.cursor()
            query = "SELECT * FROM superevents ORDER BY triggertime"
            cur.execute(query)
            sevents = cur.fetchall()
        except Exception as e:
            flash(f"Error fetching superevents: {str(e)}", 'error')
            return redirect(url_for('home'))

        superevents = []
        for se in sevents:
            superevents.append({
                'super_eventid': se['super_eventid'],
                'triggertime': se['triggertime'],
                'triggertime_isot': se['triggertime_isot'],
                'num_events': se['num_events'],
                'orbit': se['orbit'],
                'orbit_path': se['orbit_path'],
                'tag': se['tag'],
                'coincidences': se['coincidences'],
                'czt_t90': se['czt_t90'],
                'veto_t90': se['veto_t90'],
                'czt_t05': se['czt_t05'],
                'czt_t95': se['czt_t95'],
                'czt_pre': se['czt_pre'],
                'czt_post': se['czt_post'],
                'czt_total_counts': se['czt_total_counts'],
                'czt_peak_rate': se['czt_peak_rate'],
                'czt_background_rate': se['czt_background_rate'],
                'czt_t90_rejection_fraction': se['czt_t90_rejection_fraction'],
                'czt_quadrants_used': se['czt_quadrants_used'],
                'czt_time_of_peak_rate': se['czt_time_of_peak_rate'],
                'link_to_products': se['link_to_products'],
                'veto_t05': se['veto_t05'],
                'veto_t95': se['veto_t95'],
                'veto_pre': se['veto_pre'],
                'veto_post': se['veto_post'],
                'veto_total_counts': se['veto_total_counts'],
                'veto_peak_rate': se['veto_peak_rate'],
                'veto_background_rate': se['veto_background_rate'],
                'veto_t90_rejection_fraction': se['veto_t90_rejection_fraction'],
                'veto_quadrants_used': se['veto_quadrants_used'],
                'veto_time_of_peak_rate': se['veto_time_of_peak_rate'],
                'status': se['status']
            })
        return render_template('all_superevents.html', superevents=superevents)

    @app.route('/scan_superevents', methods=['POST', 'GET'])
    def scan_superevents():
        """Fetch and display superevents based on search criteria.
        
        Query Parameters:
            sdate (float): Start date in Astrosat time format
            edate (float): End date in Astrosat time format
            evttype (str): Event type filter ('all', 'none', or specific tag)

        Features:
        - Fetches superevents from the database based on the search criteria
        - Displays the superevents in a table format
        - Provides links to inspect individual superevents
        - Trigger time is displayed in UTC format
        - T90 for czt and veto are fetched from the database (not yet updated in the DB)
        - The lightcurves for 0.064s and 1.024s czt and 1.0s and 4.0s veto are displayed in the table.
        - TODO: External coincedence with other instruments is to be added.        
        Returns:
            Rendered template: scantest2.html with filtered superevents
        """

        # Handle Discard Multiple POST
        if request.method == 'POST':
            discarded_superevents = request.form.getlist('discarded_superevents')
            if discarded_superevents:
                for superevent_id in discarded_superevents:
                    event_manager.update_category(superevent_id, 'Discarded')
                flash(f"Discarded {len(discarded_superevents)} superevent(s).", 'success')
            # After update, reload the page with the same filters
            sdate = request.args.get('sdate', '')
            edate = request.args.get('edate', '')
            evttype = request.args.get('evttype', 'all')
            return redirect(url_for('scan_superevents', sdate=sdate, edate=edate, evttype=evttype))

        # Get request parameters from the query string (?sdate=...&edate=...&evttype=...)
        iso_start = request.args.get('iso_start', '')
        iso_end = request.args.get('iso_end', '')
        sdate = request.args.get('sdate', '')
        edate = request.args.get('edate', '')
        evttype = request.args.get('evttype', 'all')
        
        print("The superevent values are :: ", {
            'iso_start': iso_start, 
            'iso_end': iso_end, 
            'sdate': sdate, 
            'edate': edate, 
            'evttype': evttype
        })

        # Validate input
        if not sdate or not edate:
            return "Error: Missing start date or end date", 400

        try:
            sdate = float(sdate)
            edate = float(edate)
        except ValueError:
            return "Error: Invalid date format", 400

        # Fetch data from DB
        try:
            mdb = event_db_manager.connect()
            # Set the row factory to sqlite3.Row
            mdb.row_factory = sqlite3.Row
            cur = mdb.cursor()

            if evttype == 'none':
                query = "SELECT * FROM superevents WHERE CAST(triggertime AS REAL) BETWEEN ? AND ? AND status IS NULL ORDER BY triggertime"
                params = (sdate, edate)
            elif evttype == 'all':
                query = "SELECT * FROM superevents WHERE CAST(triggertime AS REAL) BETWEEN ? AND ? ORDER BY triggertime"
                params = (sdate, edate)
            else:
                query = "SELECT * FROM superevents WHERE CAST(triggertime AS REAL) BETWEEN ? AND ? AND status LIKE ? ORDER BY triggertime"
                params = (sdate, edate, evttype)
                # print("the evttype is ", evttype)

            cur.execute(query, params)
            sevents = cur.fetchall()
            #print headder of all the columns
            
            event_db_manager.log_db_access(
                action=f"Fetch superevents with filter {evttype}",
                table_accessed="superevents",
                query_type="SELECT"
            )
        except Exception as e:
            event_db_manager.log_db_access(
                action="Fetch superevents failed",
                table_accessed="superevents",
                query_type="SELECT",
                status="error"
            )
            flash(f"Error fetching superevents: {str(e)}", 'error')
            return redirect(url_for('home'))

        superevents = []

        # Process fetched data
        for se in sevents:
            super_eventid = se["super_eventid"]
            orbit = se["orbit"]
            # print("The orbit is :: ",orbit)
            orbit_path = se["orbit_path"]
            extracted_orbit_path = orbit_path.split("/level2/", 1)[-1]
            status = se["status"]
            print("the extracted path is :: ", extracted_orbit_path)

            # txtf, bestbin, t90_czt, t90_veto = event_manager.fetch_superevent_data(super_eventid)
            t90_czt, t90_veto = se["czt_t90"],se["veto_t90"]  # TODO just remove this and fetch these details from the DB
            #REVIEW - change it as ber the original basdir which is defined in the init.py when code is working and to be deployed
            #FIXME - Have to change the path_to_orbit_file the the dir where the data is stored
            path_to_orbit_file = os.path.join(data_products_path,extracted_orbit_path)
            event_dir = os.path.join(path_to_orbit_file, "events", super_eventid)
            t90_dir = os.path.join(base_dir, "t90results", super_eventid)
            # print("the base dir is :: ",base_dir)

            #TODO - Add the dynamic czt and veto bin selector based on the available t90 files
            czt_selected = ["0.256", "1.024"]
            veto_selected = ["1.0", "4.0"]

            snapczt_filenames = [f"{super_eventid}_Z_{bin}s.png" for bin in czt_selected]
            snapveto_filenames = [f"{super_eventid}_V_{bin}s.png" for bin in veto_selected]
            
            
            # Try to evaluate notices
            print("The snapcztpath is :: ",snapczt_filenames)
            print("The snapvetopath is :: ",snapveto_filenames)
            # try:
            #     notices = eval(txtf[-1][8:]) if txtf else []
            # except:
            #     notices = []

            superevents.append({
                'superid': se[0],
                'triggertime': astrosat_to_isot(se[1]),
                'snapczt': snapczt_filenames,
                'snapveto': snapveto_filenames,
                't90czt': t90_czt,
                't90veto': t90_veto,
                'status' : status,
                'time_since_saa': se["time_since_saa"],
                'time_to_saa': se["time_to_saa"],
                'coincidences': se["coincidences"]
                # 'notices': notices
            })

        # Debugging print
        print(f"DEBUG: Retrieved {len(superevents)} events")

        return render_template('scantest2.html', 
                             sdate=sdate, 
                             edate=edate, 
                             evttype=evttype, 
                             superevents=superevents,
                             iso_start=iso_start,
                             iso_end=iso_end)


    # Path to the T90_analysis directory (where run_t90.py and results/ live)
    T90_ANALYSIS_DIR = os.path.expanduser("~/Desktop/grb/Analysis/T90_analysis")

    # Path to the results directory
    RESULTS_DIR = os.path.join(T90_ANALYSIS_DIR, "results")

    # Ensure results directory exists
    os.makedirs(RESULTS_DIR, exist_ok=True)


    @app.route('/files/<superevent_id>/<filename>')
    def serve_file(superevent_id, filename):
        """Serve static files associated with a superevent."""
        # Connect to the DB and fetch the superevent row
        mdb = event_db_manager.connect()
        mdb.row_factory = sqlite3.Row
        cur = mdb.cursor()
        cur.execute("SELECT * FROM superevents WHERE super_eventid=?", (superevent_id,))
        se = cur.fetchone()
        if not se:
            return "Superevent not found", 404

        # orbit = se["orbit"]
        orbit_path = se["orbit_path"]
        extracted_orbit_path = orbit_path.split("/level2/", 1)[-1]
        # Use data_products_path from config.py for portability
        path_to_orbit_file = os.path.join(data_products_path, extracted_orbit_path)
        event_dir = os.path.join(path_to_orbit_file, "events", superevent_id)
        print(f"haha Serving file {filename} from {event_dir}")

        return send_from_directory(event_dir, filename)


    @app.route('/get_t90_selection/<superevent_id>', methods=['GET', 'POST'])
    def get_t90_selection(superevent_id):
        """Handle T90 interval selection using Plotly"""
        if request.method == 'POST':
            # Get the selected interval from the Plotly interface
            tstart = request.json.get('tstart')
            tstop = request.json.get('tstop')
            
            # Now call the T90 calculation with these parameters
            t90_result = event_manager.run_t90(superevent_id, {
                'tstart': tstart,
                'tstop': tstop,
                'triggertime': superevent_id.lstrip('S')
            })
            
            return jsonify(t90_result)
        
        # For GET request, return the lightcurve data for Plotly
        triggertime = superevent_id.lstrip('S')
        tbin = 1.0  # Default bin size, can be made configurable
        
        # Get the lightcurve data (similar to what's in t90_sampling_CIFT.py)
        base_path = os.path.expanduser(
            "~/Desktop/flask/CZTI-fast-transients/sandesh/data/local_level2/"
            "20250228_C07_001T02_9000006452_level2/czti/orbit/51050_V1.0"
        )
        lc_path = os.path.join(base_path, "lcs", f"51050_V1.0_{tbin}_0_Q0.lc")
        
        try:
            with fits.open(lc_path) as hdul:
                data = hdul[1].data
                time = data['TIME']
                rate = data['RATE']
                
            return jsonify({
                'time': time.tolist(),
                'rate': rate.tolist(),
                'triggertime': float(triggertime)
            })
        except Exception as e:
            return jsonify({'error': str(e)}), 500


    @app.route('/diagnostics', methods=['POST', 'GET'])
    def diagnostics():
        """Processes diagnostics for given ttime, obsid, and orbit
        Handle triggered search home page and form submission.
        """
        # Extract parameters from request
        ttime = request.args.get('ttime', '')
        obsid = request.args.get('obsid', '')
        orbit = request.args.get('orbit', '')

        if not ttime or not obsid or not orbit:
            return "Error: Missing required parameters", 400

        orbit = orbit + "_V1.0"  # Append version suffix
  
        # Initialize database
        mdb = event_db_manager.connect()
        # mdb = init_db()
        lcpath = os.path.join(base_dir, 'data', 'local_level2', obsid, 'czti', 'orbit')        
        tbins = [0.1, 1.0, 10.0]

        # Process CZTI event data
        for tbin in tbins:
            ranks_all = []
            for band in range(3):
                ranks_band = []
                for quad in range(4):
                    try:
                        tbl = Table.read(f"{lcpath}{orbit}/{orbit}_{tbin}_{band}_Q{quad}_detrended.fits")
                        lc_quad = np.array(tbl['countrate'])
                        time = np.array(tbl['time'])
                        ranks_band.append(calc_rank(lc_quad, time, ttime))
                    except:
                        ranks_band.append(None)
                ranks_all.append(ranks_band)

            eventid = f'AZT_{orbit}_{tbin}_{ttime}'
            event = [eventid, ttime, obsid, orbit, tbin] + [r for band in ranks_all for r in band]
            add_czti_event(mdb, event)

        # Process Veto event data
        for tbin in tbins[1:]:
            ranks_all = []
            for quad in range(4):
                try:
                    tbl = Table.read(f"{lcpath}{orbit}/{orbit}_veto_{tbin}_Q{quad}_detrended.fits")
                    lc_quad = np.array(tbl['vetocounts'])
                    time = np.array(tbl['time'])
                    ranks_all.append(calc_rank(lc_quad, time, ttime))
                except:
                    ranks_all.append(None)

            eventid = f'AVT_{orbit}_{tbin}_{ttime}'
            event = [eventid, ttime, obsid, orbit, tbin] + ranks_all
            add_veto_event(mdb, event)

        # Process cutoffs
        methods = ['cumsum', 'nsigma']
        for method in methods:
            for tbin in tbins:
                cutoffs = get_cutoffs(mdb, obsid, method, 'czti', tbin)[0]
                ranks_all = []
                for band in range(3):
                    ranks_band = []
                    for quad in range(4):
                        try:
                            tbl = Table.read(f"{lcpath}{orbit}/{orbit}_{tbin}_{band}_Q{quad}_detrended.fits")
                            lc_quad = np.array(tbl['countrate'])
                            time = np.array(tbl['time'])
                            cutoff = cutoffs[band * 4 + quad]
                            ranks_band.append(calc_rate(lc_quad, time, ttime, cutoff))
                        except:
                            ranks_band.append(None)
                    ranks_all.append(ranks_band)

                eventid = f'AZC_{orbit}_{tbin}_{ttime}' if method == 'cumsum' else f'AZN_{orbit}_{tbin}_{ttime}'
                event = [eventid, ttime, obsid, orbit, tbin] + [r for band in ranks_all for r in band]
                add_czti_event(mdb, event)

        # Fetch diagnostic events from DB
        cur = mdb.cursor()
        cur.execute("SELECT obsidtxt FROM cutoffs WHERE obsid=?", (obsid,))
        cutoff_events = [row[0] for row in cur.fetchall()]

        cur.execute("SELECT * FROM cutoffs WHERE obsid=?", (obsid,))
        cutoff_eventlist = cur.fetchall()

        cur.execute("SELECT eventid FROM diagnostics WHERE triggertime=?", (ttime,))
        events = [row[0] for row in cur.fetchall()]

        cur.execute(f"SELECT * FROM diagnostics WHERE eventid IN ({','.join(['?']*len(events))})", events)
        eventlist = cur.fetchall()

        data = {
            'obsid': obsid,
            'eventlist': eventlist,
            'ttime': ttime,
            'events': events,
            'cutoff_events': cutoff_events,
            'cutoff_eventlist': cutoff_eventlist
        }

        return render_template('diagnostics.html', data=data)


    @app.route('/orbit_tools', methods=['GET', 'POST'])
    def orbit_tools():
        """Handle Orbit Tools page with Orbit Inspection and Diagnostics functionality."""
        orbit_info = None
        utc_time = None
        astrosat_time = None
        dqr_link = None
        # print("The orbit tools page is called")
        if request.method == 'POST':
            action = request.form.get('action')

            if action == 'convert_to_utc':
                # Convert Astrosat time to UTC
                try:
                    astrosat_time = float(request.form.get('astrosat_time'))
                    utc_time = astrosat_to_isot(astrosat_time)  # Using correct function from astrosat_time.py
                except (ValueError, TypeError) as e:
                    flash(f"Please enter a valid Astrosat time (numeric value in seconds)", 'error')
                except Exception as e:
                    flash(f"Error converting time: {str(e)}", 'error')

            elif action == 'convert_to_astrosat':
                # Convert UTC to Astrosat time
                try:
                    utc_string = request.form.get('utc_time')
                    if 'T' not in utc_string:  # Add T separator if missing
                        utc_string = utc_string.replace(' ', 'T')
                    astrosat_time = isot_to_astrosat(utc_string)  # Using correct function from astrosat_time.py
                except ValueError as e:
                    flash(f"Please enter UTC time in format YYYY-MM-DDTHH:MM:SS", 'error')
                except Exception as e:
                    flash(f"Error converting time: {str(e)}", 'error')

            elif action == 'fetch_orbit_info':
                # Fetch orbit information from the CSV file
                orbit = request.form.get('orbit')
                # event_manager = UtilityManager(event_db_manager)  # Initialize utility_manager
                dqr_link, error, orbit_info = event_manager.get_dqr_link(orbit)
                print("\n\nthe dqr link is :: ",dqr_link)
                if error:
                    flash(f"Error fetching DQR link: {error}", 'error')
                # Fetch orbit information from the CSV file
                # orbit = request.form.get('orbit')
                # csv_path = os.path.join(base_dir, 'data', 'orbitinfo.csv')
                # try:
                #     with open(csv_path, 'r') as csvfile:
                #         reader = csv.DictReader(csvfile)
                #         for row in reader:
                #             if row['obsname'].endswith(f"_{orbit}"):
                #                 orbit_info = row
                #                 year = row['obsname'].split('_')[0][:4]
                #                 dqr_link = f"https://astrosat.iucaa.in/czti_dqr/{year}/{row['obsname']}/index.html"
                #                 break
                #     if not orbit_info:
                #         flash(f"No information found for orbit {orbit}", 'error')
                # except Exception as e:
                #     flash(f"Error reading CSV file: {str(e)}", 'error')

        return render_template('orbit_tools.html', orbit_info=orbit_info, utc_time=utc_time, astrosat_time=astrosat_time, dqr_link=dqr_link)

    @app.route('/orbit_inspection', methods=['GET', 'POST'])
    def orbit_inspection():
        """Handle orbit inspection page and display PDF files and FITS plotting options."""
        pdf_data = []
        obsnames = []
        selected_obsname = None
        detectors = ["CZT", "VETO"]
        bin_sizes = set()
        quadrants = set()
        energy_bands = ["0", "1", "2", "3"]  # CZT energy bands

        if request.method == 'POST':
            orbit = request.form.get('orbit')
            selected_obsname = request.form.get('obsname')

            if not orbit and not selected_obsname:
                flash("Please enter an orbit number or select an OBSNAME", 'error')
                return redirect(url_for('orbit_inspection'))

            # Fetch obsname(s) from the CSV file
            if orbit:
                csv_path = orbit_info_path
                try:
                    with open(csv_path, 'r') as csvfile:
                        reader = csv.DictReader(csvfile)
                        for row in reader:
                            if row['obsname'].endswith(f"_{orbit}"):
                                obsnames.append(row['obsname'])
                        if not obsnames:
                            flash(f"No OBSNAME found for orbit {orbit}", 'error')
                            return redirect(url_for('orbit_inspection'))

                        if len(obsnames) == 1:
                            # Single obsname found, proceed with fetching PDFs
                            selected_obsname = obsnames[0]
                        elif len(obsnames) > 1:
                            # Multiple obsnames found, let the user choose
                            return render_template('orbit_inspection.html', obsnames=obsnames)

                except Exception as e:
                    flash(f"Error reading CSV file: {str(e)}", 'error')
                    return redirect(url_for('orbit_inspection'))

            # Fetch PDFs and FITS files for the selected obsname
            try:
                print("The selected obsname is :: ",selected_obsname)
                parts = selected_obsname.split('_')
                base_name = '_'.join(parts[:5])  # e.g., 20250331_A13_090T01_9000006458_level2
                orbit_num = parts[5]             # e.g., 51515

                # Construct the base paths
                base_path = os.path.join(
                    data_products_path,
                    base_name,
                    "czti",
                    "orbit",
                    f"{orbit_num}"
                )
                plots_path = os.path.join(base_path, "plots")
                lcs_path = os.path.join(base_path, "lcs")

                # Fetch PDF files
                if (os.path.exists(plots_path)):
                    algorithm_folders = ['detrend', 'Cumsum', 'Nsigma', 'SumThreshold', 'TopN']
                    for algorithm in algorithm_folders:
                        algorithm_path = os.path.join(plots_path, algorithm)
                        if not os.path.exists(algorithm_path):
                            continue

                        pdf_files = glob.glob(os.path.join(algorithm_path, '*.pdf'))
                        algorithm_data = []

                        for pdf_file in pdf_files:
                            filename = os.path.basename(pdf_file)
                            if algorithm == 'detrend':
                                parts = filename.split('_')
                                detector = parts[2]
                                time_bin = parts[3].replace('.pdf', '')
                            else:
                                detector = 'CZT' if filename[2] == 'Z' else 'Veto'
                                time_bin = filename.split('_')[-1].replace('.pdf', '')

                            algorithm_data.append({
                                'detector': detector,
                                'time_bin': float(time_bin),
                                'filename': filename,
                                'path': os.path.join(algorithm, filename)
                            })

                        algorithm_data.sort(key=lambda x: (x['detector'] != 'CZT', x['time_bin']))

                        for idx, item in enumerate(algorithm_data):
                            pdf_data.append({
                                'algorithm': algorithm if idx == 0 else '',
                                'detector': item['detector'],
                                'time_bin': item['time_bin'],
                                'filename': item['filename'],
                                'path': item['path']
                            })
                        print(f"Fetched {len(algorithm_data)} PDF files for algorithm {algorithm}")

                # Fetch FITS files
                if os.path.exists(lcs_path):
                    lc_files = glob.glob(os.path.join(lcs_path, '*'))
                    for lc_file in lc_files:
                        filename = os.path.basename(lc_file)
                        parts = filename.split('_')
                        if "veto" in filename:
                            bin_sizes.add(parts[3])
                            quadrants.add(parts[5][1])
                        else:
                            bin_sizes.add(parts[2])
                            quadrants.add(parts[4][1])

            except Exception as e:
                flash(f"Error processing OBSNAME: {str(e)}", 'error')
                return redirect(url_for('orbit_inspection'))

        config_path = os.path.join(base_dir,'..', 'blind_search', 'config.yaml')
        with open(config_path, 'r') as file:
            config = yaml.safe_load(file)

        return render_template(
            'orbit_inspection.html',
            pdf_data=pdf_data,
            obsnames=obsnames if len(obsnames) > 1 else None,
            selected_obsname=selected_obsname,
            detectors=detectors,
            bin_sizes=sorted(bin_sizes),            quadrants=sorted(quadrants),
            energy_bands=energy_bands,
            config=config
        )


    @app.route('/plot_fits', methods=['POST'])
    def plot_fits():
        """Generate an interactive plot for the selected FITS file(s) and quadrants."""
        detector = request.form.get('detector')
        bin_size = request.form.get('bin_size')
        energy_band = request.form.get('energy_band')
        quadrants = request.form.getlist('quadrant')
        orbit = request.form.get('orbit')
        # if orbit and orbit.isdigit():
        #     orbit = f"{orbit}_V1.0"  # Append '_V1.0' to the orbit value
        
        if not detector or not bin_size or not energy_band or not orbit or not quadrants:
            return jsonify({'error': 'Missing required parameters'}), 400

        # Use UtilityManager to generate the plot
        utility_manager = UtilityManager(event_db_manager)  # Pass your db_manager instance
        fig = utility_manager.generate_lc_plot(detector, bin_size, energy_band, orbit, quadrants)

        # Return the Plotly figure as JSON
        return jsonify(fig.to_json())


    @app.route('/<path:pdf_path>')
    def serve_orbit_pdf(pdf_path):
        print("entered the serve_orbit_pdf function")
        """Serve PDF files from the orbit inspection directory.
        
        Args:
            pdf_path (str): Relative path to the PDF file
            
        Returns:
            File response: The requested PDF file
        """
        app.logger.info(f"Requested PDF path: {pdf_path}")
        # Extract base path components from the full path
        print(f"PDF Path: {pdf_path}")
        parts = pdf_path.split('/')
        app.logger.info(f"Parts: {parts}")    

        base_path = os.path.join(
            os.path.expanduser("~/Desktop/flask/CZTI-fast-transients/sandesh/data/local_level2/20250228_C07_001T02_9000006452_level2"),  # base_name
            "czti",
            "orbit",
            "51050_V1.0",  # orbit_num_V1.0
            "plots",
            parts[0], 
            
        )
        app.logger.info(f"Serving PDF from base path: {base_path}")
        app.logger.info(f"Serving PDF file: {'/'.join(parts[1:])}")
        
        return send_from_directory(base_path, '/'.join(parts[1:]))


    @app.route('/generate_gcn', methods=['POST'])
    def generate_gcn():
        """Generate GCN draft using the UtilityManager."""
        try:
            result = event_manager.generate_gcn(request.form)
            return jsonify(result)
        except Exception as e:
            return jsonify({
                'success': False,
                'error': str(e)
            })

    @app.route('/download_gcn/<grb_name>')
    def download_gcn(grb_name):
        """Serve the generated GCN draft for download."""
        try:
            # Define the path to the GCN draft file
            draft_path = f"/home/sandesh/Desktop/grb/Analysis/grb_data/{grb_name}/{grb_name}_DetectionMail.txt"
            
            # Check if the file exists
            if not os.path.exists(draft_path):
                flash(f"GCN draft for {grb_name} not found.", 'error')
                return redirect(url_for('inspect', superevent_id=f"S{grb_name}"))
            
            # Serve the file for download
            return send_from_directory(
                os.path.dirname(draft_path),
                os.path.basename(draft_path),
                as_attachment=True,
                download_name=f"{grb_name}_GCN_Draft.txt"
            )
        except Exception as e:
            flash(f"Error downloading GCN draft: {str(e)}", 'error')
            return redirect(url_for('inspect', superevent_id=f"S{grb_name}"))
