from astropy.time import Time
import os

class GCNGenerator:
    def __init__(self, form_data):
        """Initialize GCN generator with form data."""
        self.grb_name = form_data.get('grb_name')
        self.instrument_detected = int(form_data.get('instrument_detected', 0))
        self.t90_instrument = form_data.get('t90_instrument')
        self.ml_pipeline = form_data.get('ml_pipeline')
        self.multiple_peak = form_data.get('grb_peaks')
        self.compton_counts = int(form_data.get('grb_comptons', 0))
        self.gcn_count = int(form_data.get('grb_coinsidence', 0))
        self.notice_type = form_data.get('notice_type', '0')
        self.instrument_details = [
            form_data.get(f'instrument_detail_{i+1}')
            for i in range(self.gcn_count)
            if form_data.get(f'instrument_detail_{i+1}')
        ]
        self.grb_characteristics = form_data.get('grb_characteristics')
        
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

        # ML pipeline text
        if self.ml_pipeline == 'yes':
            analysis = "Analysis of AstroSat CZTI data with the ML pipeline (Abraham et al., 2021, MNRAS, 504, 3084) and the CIFT framework"
        else:
            analysis = "Analysis of AstroSat CZTI data with the CIFT framework"
            
        body = f"{analysis} (Sharma et al., 2021, JApA, 42, 73) showed the detection of a {self.grb_characteristics} GRB {self.grb_name[3:]}"
        #REVIEW - debugging
        # print("what the heck is the grb :: ",{self.grb_characteristics})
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
        peak_text = "The light curve showed multiple peaks of emission with the strongest peak at" if self.multiple_peak == 'yes' else "The light curve peaks at"
        
        text = []
        # Add CZTI detection details if applicable
        if self.instrument_detected in [1, 3]:
            text.append("The source was clearly detected in the CZT detectors in the 20-200 keV energy range.")
            # Add T90 details from file if available
            # ...

        # Add Veto detection details if applicable
        if self.instrument_detected in [2, 3]:
            text.append("The source was clearly detected in the CsI anticoincidence (Veto) detector in the 100-500 keV energy range.")
            # Add T90 details from file if available
            # ...

        # Add Compton information if available
        if self.compton_counts > 0:
            text.append(f"In the preliminary analysis, we find {self.compton_counts} Compton events associated with this event.")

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
