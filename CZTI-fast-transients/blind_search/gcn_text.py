from astropy.time import Time
import os

class GCNGenerator:
    def __init__(self, form_data):
        """Initialize GCN generator with form data."""
        self.grb_name = form_data.get('grb_name')
        self.instrument_detected = int(form_data.get('instrument_detected'))
        self.t90_instrument = form_data.get('t90_instrument')
        self.ml_pipeline = form_data.get('ml_pipeline')
        self.multiple_peak = form_data.get('grb_peaks')
        self.compton_counts = int(form_data.get('grb_comptons', '0'))
        self.gcn_count = int(form_data.get('grb_coinsidence', 0))
        self.notice_type = form_data.get('notice_type', '0')
        self.instrument_details = [
            form_data.get(f'instrument_detail_{i+1}')
            for i in range(self.gcn_count)
            if form_data.get(f'instrument_detail_{i+1}')
        ]
        self.characteristics = form_data.get('grb_characteristics', '')
        
        # Base path for GRB data
        self.grb_base_path = "/home/sandesh/Desktop/grb/Analysis/grb_data"
        
    def read_grb_info(self):
        """Read GRB information from the data file."""
        grb_file = f"{self.grb_base_path}/{self.grb_name}/{self.grb_name}.txt"
        if not os.path.exists(grb_file):
            return None
            
        with open(grb_file, 'r') as f:
            lines = f.readlines()
            
        # Extract basic info
        trigger_time = lines[7].split()[1]
        date = lines[1].split()[1]
        time = lines[2].split()[1]
        obs_info = lines[5].split()[1][9:30]
        ra = float(lines[3].split()[1])
        dec = float(lines[4].split()[1])
        
        return {
            'trigger_time': trigger_time,
            'date': date,
            'time': time,
            'obs_info': obs_info,
            'ra': ra,
            'dec': dec
        }

    def read_t90_data(self, detector_type):
        """Read T90 analysis data from file."""
        try:
            grb_folder = f"{self.grb_base_path}/{self.grb_name}"
            # Find the appropriate T90 file
            for file in os.listdir(grb_folder):
                if file.endswith('.txt') and detector_type in file and 't90' in file:
                    with open(os.path.join(grb_folder, file), 'r') as f:
                        content = f.readlines()
                    
                    # Extract required information
                    quad_line = content[0]
                    quad_count = len([x for x in quad_line if x.isdigit()])
                    peak_time = content[5].split()[-1].strip()  # Get UTC time
                    
                    # Parse background rate
                    bg_line = content[6].split()
                    bg_rate = int(float(bg_line[3]))
                    bg_plus = int(float(bg_line[4].strip('(+')))
                    bg_minus = int(float(bg_line[5].strip(')-')))
                    
                    # Parse peak rate
                    peak_line = content[7].split()
                    peak_rate = int(float(peak_line[5]))
                    peak_plus = int(float(peak_line[6].strip('(+')))
                    peak_minus = int(float(peak_line[7].strip(')-')))
                    
                    # Parse total counts
                    total_line = content[8].split()
                    total_counts = int(float(total_line[2]))
                    total_plus = int(float(total_line[3].strip('(+')))
                    total_minus = int(float(total_line[4].strip(')-')))
                    
                    # Parse T90
                    t90_line = content[9].split()
                    t90_val = float(t90_line[2])
                    t90_plus = float(t90_line[3].strip('(+'))
                    t90_minus = float(t90_line[4].strip(')-'))

                    quad_desc = {
                        1: "data of one quadrant (out of four)",
                        2: "combined data of two quadrants (out of four)",
                        3: "combined data of three quadrants (out of four)",
                        4: "combined data of all quadrants"
                    }

                    return {
                        'peak_time': peak_time,
                        'peak_rate': f"{peak_rate} (+{peak_plus}, -{peak_minus})",
                        'bg_rate': f"{bg_rate} (+{bg_plus}, -{bg_minus})",
                        'total_counts': f"{total_counts} (+{total_plus}, -{total_minus})",
                        't90': f"{t90_val:.2f} (+{t90_plus:.2f}, -{t90_minus:.2f})",
                        'quad_desc': quad_desc.get(quad_count, "")
                    }
            return None
        except Exception as e:
            print(f"Error reading T90 data: {e}")
            return None

    def generate_header(self):
        """Generate mail header section."""
        header = f"New GRB Detected: {self.grb_name}\n"
        
        if self.instrument_detected == 1:
            header += "The GRB is detected in CZTI. Please find the attached spectrograms and T90 result."
        elif self.instrument_detected == 2:
            header += "The GRB is detected in Veto. Please find the attached spectrograms and T90 result."
        elif self.instrument_detected == 3:
            t90_text = {
                '1': 'CZTI',
                '2': 'Veto',
                '3': 'CZTI and Veto'
            }.get(self.t90_instrument, '')
            header += f"The GRB is detected in CZTI and Veto. Please find the attached spectrograms and T90 result for {t90_text}."
            
        return header

    def generate_instrument_section(self):
        """Generate the instrument detection section."""
        text = []
        grb_info = self.read_grb_info()
        
        if grb_info:
            text.append(f"Trigger Time: {grb_info['trigger_time']} (UTC: {grb_info['date']} {grb_info['time']})")
            text.append(f"Observation: {grb_info['obs_info']}")
            text.append(f"RA: {grb_info['ra']:.2f}")
            text.append(f"Dec: {grb_info['dec']:.2f}")
        
        return "\n".join(text)

    def generate_gcn_body(self):
        """Generate main GCN text body."""
        authors = "S. Salunke(IUCAA), G. Waratkar (IITB), A. Vibhute (IUCAA), V. Bhalerao (IITB), D. Bhattacharya (Ashoka University/IUCAA), A. R. Rao (IUCAA/TIFR), and S. Vadawale (PRL) report on behalf of the AstroSat CZTI collaboration:"

        if self.ml_pipeline == 'yes':
            analysis = "Analysis of AstroSat CZTI data with the ML pipeline (Abraham et al., 2021, MNRAS, 504, 3084) and the CIFT framework"
        else:
            analysis = "Analysis of AstroSat CZTI data with the CIFT framework"
            
        body = f"{analysis} (Sharma et al., 2021, JApA, 42, 73) showed the detection of "
        
        # Add characteristics to GRB description
        if self.characteristics:
            body += f"a {self.characteristics} GRB {self.grb_name[3:]}"
        else:
            body += f"a GRB {self.grb_name[3:]}"

        # Add coincidence details if any
        if self.gcn_count > 0:
            coincidences = []
            for detail in self.instrument_details:
                if self.notice_type == '0':  # GCN Circular
                    inst, author, circ = detail.split(',')
                    coincidences.append(f"{inst.strip()} ({author.strip()}, GCN Circ. {circ.strip()})")
                else:  # Trigger Notice
                    inst, number = detail.split(',')
                    coincidences.append(f"{inst.strip()} (Trigger Num. {number.strip()})")
            
            body += " which was also detected by " + ", ".join(coincidences)

        body += "."
        return f"{authors}\n\n{body}"

    def generate_detection_details(self):
        """Generate detection details section."""
        text = []
        peak_text = "The light curve showed multiple peaks of emission with the strongest peak at" if self.multiple_peak == 'yes' else "The light curve peaks at"
        
        # Add CZTI detection details
        if self.instrument_detected in [1, 3]:
            czti_data = self.read_t90_data('czt')
            text.append("The source was clearly detected in the CZT detectors in the 20-200 keV energy range.")
            if czti_data:
                text.append(f"{peak_text} {czti_data['peak_time']} UTC.")
                text.append(f"The measured peak count rate associated with the burst is {czti_data['peak_rate']} counts/s "
                          f"above the background in the {czti_data['quad_desc']}, with a total of {czti_data['total_counts']} counts.")
                text.append(f"The local mean background count rate was {czti_data['bg_rate']} counts/s.")
                text.append(f"Using cumulative rates, we measure a T90 of {czti_data['t90']} s.")

        # Add Veto detection details
        if self.instrument_detected in [2, 3]:
            veto_data = self.read_t90_data('veto')
            if self.instrument_detected == 3:
                text.append("\nThe source was also clearly detected in the CsI anticoincidence (Veto) detector in the 100-500 keV energy range.")
            else:
                text.append("The source was clearly detected in the CsI anticoincidence (Veto) detector in the 100-500 keV energy range.")
            
            if veto_data:
                text.append(f"{peak_text} {veto_data['peak_time']} UTC.")
                text.append(f"The measured peak count rate associated with the burst is {veto_data['peak_rate']} counts/s "
                          f"above the background in the {veto_data['quad_desc']}, with a total of {veto_data['total_counts']} counts.")
                text.append(f"The local mean background count rate was {veto_data['bg_rate']} counts/s.")
                text.append(f"We measure a T90 of {veto_data['t90']} s from the cumulative Veto light curve.")

        # Add Compton information if available
        if self.compton_counts > 0:
            text.append(f"\nIn the preliminary analysis, we find {self.compton_counts} Compton events associated with this event.")

        return "\n".join(text)

    def generate_full_text(self):
        """Generate complete GCN text."""
        sections = [
            self.generate_header(),
            "\n--- AstroSat Data ---",
            self.generate_instrument_section(),
            "\n--- GCN Draft ---",
            f"GRB {self.grb_name[-7:]}: AstroSat CZTI detection",
            self.generate_gcn_body(),
            self.generate_detection_details(),
            "\nCZTI is built by a TIFR-led consortium of institutes across India, including VSSC, URSC, IUCAA, SAC, and PRL. The Indian Space Research Organisation funded, managed, and facilitated the project.",
            "\nCZTI GRB detections are reported regularly on the payload site at:\nhttp://astrosat.iucaa.in/czti/?q=grb"
        ]
        
        return "\n\n".join(filter(None, sections))
