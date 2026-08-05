from astropy.time import Time
import os

class GCNGenerator:
    def __init__(self, form_data):
        """Initialize GCN generator with form data."""
        self.processor_name = form_data.get('processor_name')
        self.grb_name = form_data.get('grb_name')
        self.instrument_detected = int(form_data.get('instrument_detected', 0))
        self.t90_instrument = form_data.get('t90_instrument')
        self.ml_pipeline = form_data.get('ml_pipeline')
        self.multiple_peak = form_data.get('grb_peaks')
        self.compton_counts = int(form_data.get('grb_comptons', 0))
        self.gcn_count = int(form_data.get('grb_coinsidence', 0))
        self.notice_type = form_data.get('notice_type', '0')
        self.instrument_details = form_data.get('instrument_details', [])
        self.grb_characteristics = form_data.get('grb_characteristics')
        
        # Store T90 data
        self.t90_data = form_data.get('t90_data', {})
        self.czt_data = self.t90_data.get('czt', {})
        self.veto_data = self.t90_data.get('veto', {})
        
        # Base path for GRB data
        self.grb_base_path = "/home/sandesh/Desktop/grb/Analysis/grb_data"
        
        # Store generated content for later retrieval
        self.generated_content = None
        
    def format_peak_time(self, peak_time_str):
        """Convert peak time to UTC format."""
        try:
            t = Time(float(peak_time_str), format='unix')
            return t.strftime('%Y-%m-%d %H:%M:%S.%f')[:-3] + ' UTC'
        except:
            return peak_time_str
        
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
        
        if self.t90_instrument == '1':
            header += "The GRB is detected in CZTI. Please find the attached spectrograms and T90 result."
        elif self.t90_instrument == '2':
            header += "The GRB is detected in Veto. Please find the attached spectrograms and T90 result."
        elif self.t90_instrument == '3':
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
        #access the processor name from the form data
        authors = f"{self.processor_name}, G. Waratkar (IITB), A. Vibhute (IUCAA), V. Bhalerao (IITB), D. Bhattacharya (Ashoka University/IUCAA), A. R. Rao (IUCAA/TIFR), and S. Vadawale (PRL) report on behalf of the AstroSat CZTI collaboration:"

        # ML pipeline text
        if self.ml_pipeline == 'yes':
            analysis = "Analysis of AstroSat CZTI data with the ML pipeline (Abraham et al., 2021, MNRAS, 504, 3084) and the CIFT framework"
        else:
            analysis = "Analysis of AstroSat CZTI data with the CIFT framework"
        #if grb characteristics exists then print it else print nothing go to the next line
        body = f"{analysis} (Sharma et al., 2021, JApA, 42, 73) showed the detection of a {self.grb_characteristics} GRB {self.grb_name[3:]}" if self.grb_characteristics else f"{analysis} (Sharma et al., 2021, JApA, 42, 73) showed the detection of GRB {self.grb_name[3:]}"
        # body2=f"GRB {self.grb_name[3:]}"
        #REVIEW - debugging
        # print("what the heck is the grb :: ",{self.grb_characteristics})
        # Add coincidence details if any
        if self.gcn_count > 0:
            coincidences = []
            for detail in self.instrument_details:
                print(f"Processing detail: {detail}")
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
        print("-------------- Generating detection details ----------------")
        peak_text = "The light curve showed multiple peaks of emission with the strongest peak at" if self.multiple_peak == 'yes' else "The light curve peaks at"
        print(f"instrument_detected: {self.t90_instrument}, multiple_peak: {self.multiple_peak}")
        text = []
        # Add CZTI detection details if applicable
        if self.t90_instrument in ['1', '3']:
            print("Adding CZTI detection details")
            text.append("The source was clearly detected in the CZT detectors in the 20-200 keV energy range.")
            
            # Format peak time
            # if self.czt_data.get('peak_time'):
                # peak_time = self.format_peak_time(self.czt_data.get('peak_time'))
                # text.append(f"{peak_text} {peak_time}.")
            

            #total counts for czti
            total_counts = self.czt_data.get('total_counts_value')
            total_counts_error_plus = self.czt_data.get('total_counts_error_plus')
            total_counts_error_minus = self.czt_data.get('total_counts_error_minus')

            # Peak rate with errors
            peak_rate = self.czt_data.get('peak_rate_value')
            peak_rate_plus = self.czt_data.get('peak_rate_error_plus')
            peak_rate_minus = self.czt_data.get('peak_rate_error_minus')

            #quad used for czti
            quad_used = self.czt_data.get('quad_used', '')
            
            if peak_rate:
                rate_text = f"The measured peak count rate associated with the burst is {peak_rate}"
                if peak_rate_plus and peak_rate_minus:
                    rate_text += f" (+{peak_rate_plus}, -{peak_rate_minus})"
                rate_text += " counts/s above the background"
                if quad_used:
                    rate_text += f" in the combined data of quadrants {quad_used}"
                if total_counts:
                    rate_text += f", with a total of {total_counts}"
                    if total_counts_error_plus and total_counts_error_minus:
                        rate_text += f" (+{total_counts_error_plus}, -{total_counts_error_minus})"
                    rate_text += " counts"
                rate_text += "."
                text.append(rate_text)
            

            # Background rate with errors
            bg_rate = self.czt_data.get('bg_rate_value')
            bg_rate_plus = self.czt_data.get('bg_rate_error_plus')
            bg_rate_minus = self.czt_data.get('bg_rate_error_minus')
            
            if bg_rate:
                bg_text = f"The local mean background count rate was {bg_rate}"
                if bg_rate_plus and bg_rate_minus:
                    bg_text += f" (+{bg_rate_plus}, -{bg_rate_minus})"
                bg_text += " counts/s."
                text.append(bg_text)
            
            # T90 with errors
            t90 = self.czt_data.get('t90_value')
            t90_plus = self.czt_data.get('t90_error_plus')
            t90_minus = self.czt_data.get('t90_error_minus')
            
            if t90:
                t90_text = f"We measure a T90 of {t90}"
                if t90_plus and t90_minus:
                    t90_text += f" (+{t90_plus}, -{t90_minus})"
                t90_text += " s from the cumulative CZT light curve."
                text.append(t90_text)

        # Add Veto detection details if applicable
        if self.t90_instrument in ['2', '3']:
            print("Adding Veto detection details")
            text.append("The source was clearly detected in the CsI anticoincidence (Veto) detector in the 100-500 keV energy range.")
            
            # Format peak time for veto
            # if self.veto_data.get('peak_time'):
                # peak_time = self.format_peak_time(self.veto_data.get('peak_time'))
                # text.append(f"{peak_text} {peak_time}.")
            
            #total counts for veto
            total_counts = self.veto_data.get('total_counts_value')
            total_counts_error_plus = self.veto_data.get('total_counts_error_plus')
            total_counts_error_minus = self.veto_data.get('total_counts_error_minus')

            #quad used for veto
            quad_used = self.veto_data.get('quad_used', '')

            # Peak rate with errors for veto
            peak_rate = self.veto_data.get('peak_rate_value')
            peak_rate_plus = self.veto_data.get('peak_rate_error_plus')
            peak_rate_minus = self.veto_data.get('peak_rate_error_minus')
            
            if peak_rate:
                rate_text = f"The measured peak count rate associated with the burst is {peak_rate}"
                if peak_rate_plus and peak_rate_minus:
                    rate_text += f" (+{peak_rate_plus}, -{peak_rate_minus})"
                rate_text += " counts/s above the background"
                if quad_used:
                    rate_text += f" in the combined data of quadrants {quad_used}"
                if total_counts:
                    total_counts = self.veto_data.get('total_counts_value')
                    total_counts_error_plus = self.veto_data.get('total_counts_error_plus')
                    total_counts_error_minus = self.veto_data.get('total_counts_error_minus')
                    rate_text += f", with a total of {total_counts}"
                    if total_counts_error_plus and total_counts_error_minus:
                        rate_text += f" (+{total_counts_error_plus}, -{total_counts_error_minus})"
                    rate_text += " counts"
                rate_text += "."
                text.append(rate_text)
            
            # Background rate with errors for veto
            bg_rate = self.veto_data.get('bg_rate_value')
            bg_rate_plus = self.veto_data.get('bg_rate_error_plus')
            bg_rate_minus = self.veto_data.get('bg_rate_error_minus')
            
            if bg_rate:
                bg_text = f"The local mean background count rate was {bg_rate}"
                if bg_rate_plus and bg_rate_minus:
                    bg_text += f" (+{bg_rate_plus}, -{bg_rate_minus})"
                bg_text += " counts/s."
                text.append(bg_text)
            
            # T90 with errors for veto
            t90 = self.veto_data.get('t90_value')
            t90_plus = self.veto_data.get('t90_error_plus')
            t90_minus = self.veto_data.get('t90_error_minus')
            
            if t90:
                t90_text = f"We measure a T90 of {t90}"
                if t90_plus and t90_minus:
                    t90_text += f" (+{t90_plus}, -{t90_minus})"
                t90_text += " s from the cumulative Veto light curve."
                text.append(t90_text)

        # Add Compton information if available
        if self.compton_counts > 0:
            text.append(f"In the preliminary analysis, we find {self.compton_counts} Compton events associated with this event.")
        
        if self.instrument_detected == 3 and self.t90_instrument in ['1', '2']:
            if self.t90_instrument == '1':
                text.append("\nThe source was also faintly detected in the CsI anticoincidence (Veto) detector in the 100-500 keV energy ")
            elif self.t90_instrument == '2':
                text.append("\nThe source was also faintly detected in the CZT detectors in the 20-200 keV energy range.")
        print(f"Generated detection details: {text}")
        print("-------------- Finished generating detection details ----------------")
        return "\n".join(text)

    def generate_full_text(self):
        """Generate complete GCN text."""
        print("-------------- Generating full GCN text ----------------")
        print(f"self.instrument_detected: {self.t90_instrument}, self.grb_name: {self.grb_name}")
        sections = [
            self.generate_header(),
            # "\n--- AstroSat Data ---",
            # self.generate_instrument_section(),
            "\n--- GCN Draft ---",
            f"GRB {self.grb_name}: AstroSat CZTI detection",
            self.generate_gcn_body(),
            self.generate_detection_details(),
            "\nCZTI is built by a TIFR-led consortium of institutes across India, including VSSC, URSC, IUCAA, SAC, and PRL. The Indian Space Research Organisation funded, managed, and facilitated the project.",
            "\nCZTI GRB detections are reported regularly on the payload site at:\nhttp://astrosat.iucaa.in/czti/?q=grb"
        ]
        print("-------------- Finished generating full GCN text ----------------")
        return "\n\n".join(filter(None, sections))

    def generate_gcn_response(self):
        """Generate complete GCN response with all sections."""
        try:
            full_text = self.generate_full_text()
            self.generated_content = full_text  # Store for later retrieval
            return {
                'success': True,
                'gcn_content': full_text,
                'processor_name': self.processor_name,
                'grb_name': self.grb_name
            }
        except Exception as e:
            return {
                'success': False,
                'error': str(e)
            }
    
    def get_generated_content(self):
        """Get the previously generated GCN content."""
        return self.generated_content
