import argparse
import os
import fnmatch
import numpy as np
import re

parser = argparse.ArgumentParser()
parser.add_argument("triggertime", help="Trigger Time", type= str)
parser.add_argument("--czt", help="t90 value for czti detection", default = None, type= str)
parser.add_argument("--veto", help="t90 value for veto detection", default = None, type= str)
args = parser.parse_args()

time = args.triggertime
t90_czt = args.czt
t90_veto = args.veto

if t90_czt is not None:
    t90_val_czt = t90_czt
else:
    t90_val_czt = '*'

if t90_veto is not None:
    t90_val_veto = t90_veto
else:
    t90_val_veto = '*'

for files in os.listdir('./results'):
    if fnmatch.fnmatch(files, f't90_{time}*_czt_{t90_val_czt}.txt'):
        czt_name = files
        Czt_file = True
        m = re.search('.*_(.+?)_czt', czt_name)
        if m:
            czt_bin = m.group(1)
    if fnmatch.fnmatch(files, f't90_{time}*_veto_{t90_val_veto}.txt'):
        veto_name = files
        Veto_file = True
        k = re.search('.*_(.+?)_veto', veto_name)
        if k:
            veto_bin = k.group(1)


try:
    czt = open('results/' + czt_name, 'r')
    czti = czt.readlines()
except:
    print('No CZTI file')
    Czt_file = False

try:
    vet = open('results/' + veto_name, 'r')
    veto = vet.readlines()
except:
    print('No Veto file')
    Veto_file = False


gcn = open('GCN/GCN_email_draft', 'w')
if Veto_file != False and Czt_file!=False:
    gcn.write("""New detection: 
The GRB __Name_this_grb__ is detected in both CZTI and Veto. Please find the attached spectrograms (CZTI and Veto) and T90 results.
""")
elif Czt_file == False:
    gcn.write("""New detection: 
The GRB __Name_this_grb__ is detected in Veto. Please find the attached spectrograms (Veto) and T90 results.
""")
else:
    gcn.write("""New detection: 
The GRB __Name_this_grb__ is detected in CZTI. Please find the attached spectrograms (CZTI) and T90 results.
""")
gcn.close()


gcn_n = open('GCN/GCN_email_draft', 'a')
gcn_n.write(f"""Trigger time: {time} (UTC: __insert_utc_time__)
Observation: __insert_obsid__
Orbit: __insert_orbit__
""")
# RA: __insert_ra__
# DEC: __insert_dec__
# Theta: __insert_theta__
# Phi: __insert_phi__

def num_quad(string_val):
    quads = string_val[0].split()
    n_a = ['A', 'B', 'C', 'D']
    quads_used = ''
    for i in range(2,len(quads)):
        if i == 2:
            quads_used = quads_used + n_a[int(quads[i][1])] + ', '
        elif i == len(quads) - 1:
            quads_used = quads_used + n_a[int(quads[i][0])] 
        else:
            quads_used = quads_used + n_a[int(quads[i][0])] + ', '
    return quads_used

if Czt_file ==True:
    quads_used = num_quad(czti)
    gcn_n.write(f"""
Parameters of the GRB (from CZT):
Quadrants Used: {quads_used}
Time Binning: {czt_bin} s
Time of Peak Rate: {czti[5].split()[4]}
Background Rate: {" ".join(czti[6].split()[2:])}
Peak Rate above Background: {" ".join(czti[7].split()[4:])}
Total Counts: {" ".join(czti[8].split()[2:])}
T90: {" ".join(czti[9].split()[1:])}
""")
else:
    print('No czt file provided')

if Veto_file == True:
    quads_used = num_quad(veto)
    gcn_n.write(f"""
Parameters of the GRB (from Veto):
Quadrants Used: {quads_used}
Time Binning: {veto_bin} s
Time of Peak Rate: {veto[5].split()[4]}
Background Rate: {" ".join(veto[6].split()[2:])}
Peak Rate above Background: {" ".join(veto[7].split()[4:])}
Total Counts: {" ".join(veto[8].split()[2:])}
T90: {" ".join(veto[9].split()[1:])}
""")
else:
    print('No veto file provided')

gcn_n.write(f"""
GCN Draft:

GRB __Name_this_grb__: AstroSat CZTI detection.

M. Dixit (IITB), G. Waratkar (IITB), A. Vibhute (IUCAA), V. Bhalerao (IITB), D. Bhattacharya (Ashoka University/IUCAA), A. R. Rao (IUCAA/TIFR), and S. Vadawale (PRL) report on behalf of the AstroSat CZTI collaboration:

Analysis of AstroSat CZTI data with the CIFT framework (Sharma et al., 2021, JApA, 42, 73) showed the detection of GRB __Name_this_grb__ which was also detected by __ref__ (GCN Circ. __number__).
""")

if Czt_file == True:
    gcn_n.write(f"""
The source was clearly detected in the 20-200 keV energy range. The light curve peaks at __insert_utc_time__ UTC. The measured peak count rate associated with the burst is {" ".join(czti[7].split()[4:])} above the background in the combined data of __check_num__ all quadrants, with a total of {" ".join(czti[8].split()[2:])}. The local mean background count rate was {" ".join(czti[6].split()[2:])}. Using cumulative rates, we measure a T90 of {" ".join(czti[9].split()[1:])}.
""")
if Veto_file == True:
    gcn_n.write(f"""
It was also clearly detected in the CsI anticoincidence (Veto) detector in the 100-500 keV energy range. The light curve peaks at __insert_utc_time__ UTC. The measured peak count rate is {" ".join(veto[7].split()[4:])} above the background in the combined Veto data of __check_num__ all quadrants, with a total of {" ".join(veto[8].split()[2:])}. The local mean background count rate was {" ".join(veto[6].split()[2:])}. We measure a T90 of {" ".join(veto[9].split()[1:])} from the cumulative Veto light curve.
""")
gcn_n.write("""
CZTI GRB detections are reported regularly on the payload site at http://astrosat.iucaa.in/czti/?q=grb. CZTI is built by a TIFR-led consortium of institutes across India, including VSSC, URSC, IUCAA, SAC, and PRL. The Indian Space Research Organisation funded, managed, and facilitated the project.
Links:
------
[1] http://astrosat.iucaa.in/czti/?q=grb """)
gcn_n.close()

### GCN Draft

final_draft = open('GCN/GCN_draft', 'w')
final_draft.write(f"""GCN Draft:

GRB __Name_this_grb__: AstroSat CZTI detection.
M. Dixit (IITB), G. Waratkar (IITB), A. Vibhute (IUCAA), V. Bhalerao (IITB), D. Bhattacharya (Ashoka University/IUCAA), A. R. Rao (IUCAA/TIFR), and S. Vadawale (PRL) report on behalf of the AstroSat CZTI collaboration:

Analysis of AstroSat CZTI data with the CIFT framework (Sharma et al., 2021, JApA, 42, 73) showed the detection of GRB __Name_this_grb__ which was also detected by __ref__ (GCN Circ. __number__).
""")
final_draft.close()

final_draft = open('GCN/GCN_draft', 'a')
if Czt_file == True:
    final_draft.write(f"""
The source was clearly detected in the 20-200 keV energy range. The light curve peaks at __insert_utc_time__ UTC. The measured peak count rate associated with the burst is {" ".join(czti[7].split()[4:])} above the background in the combined data of __check_num__ all quadrants, with a total of {" ".join(czti[8].split()[2:])}. The local mean background count rate was {" ".join(czti[6].split()[2:])}. Using cumulative rates, we measure a T90 of {" ".join(czti[9].split()[1:])}.
""")
if Veto_file == True:
    final_draft.write(f"""
It was also clearly detected in the CsI anticoincidence (Veto) detector in the 100-500 keV energy range. The light curve peaks at __insert_utc_time__ UTC. The measured peak count rate is {" ".join(veto[7].split()[4:])} above the background in the combined Veto data of __check_num__ all quadrants, with a total of {" ".join(veto[8].split()[2:])}. The local mean background count rate was {" ".join(veto[6].split()[2:])}. We measure a T90 of {" ".join(veto[9].split()[1:])} from the cumulative Veto light curve.
""")

final_draft.write("""
CZTI GRB detections are reported regularly on the payload site at http://astrosat.iucaa.in/czti/?q=grb. CZTI is built by a TIFR-led consortium of institutes across India, including VSSC, URSC, IUCAA, SAC, and PRL. The Indian Space Research Organisation funded, managed, and facilitated the project.
Links:
------
[1] http://astrosat.iucaa.in/czti/?q=grb """)
final_draft.close()

