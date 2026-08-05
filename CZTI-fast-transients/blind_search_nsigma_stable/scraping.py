import requests
import pandas as pd
import subprocess
from tqdm import tqdm
from bs4 import BeautifulSoup

URL = "https://astrosat.iucaa.in/czti/grb"  # URL of the GRB monitor page webpage
ORBIT_HANDLER: str = "/home/czti/user_area/abhinav/CZTI-fast-transients/blind_search/OrbitHandler.py"   # Path to OrbitHandler script 
PROCESS_DATA = True  # Set to True to process data after scraping

# Send request
response = requests.get(URL)
response.raise_for_status()   # stops if request fails
# Parse HTML
soup = BeautifulSoup(response.text, "html.parser")

# Find the first table on the page
table = soup.find("table")

# Extract table headers
headers = [th.text.strip() for th in table.find_all("th")]

# Extract table rows
rows = []
for tr in table.find_all("tr")[1:]:   # skip header row
    cells = [td.text.strip() for td in tr.find_all("td")]
    if cells:
        rows.append(cells)

# Create DataFrame
df = pd.DataFrame(rows)

try:
    orbitinfo_url = "https://web.iucaa.in/~astrosat/czti_dqr/orbitinfo.csv"
    # Uncomment to actually download:
    r = requests.get(orbitinfo_url)
    with open('/home/czti/user_area/abhinav/orbitinfo.csv', "wb") as f:
        f.write(r.content)
except:
    pass
df3 = pd.read_csv('/home/czti/user_area/abhinav/orbitinfo.csv')

data = {
    "GRB Name":[],
    "Astrosat Time":[],
    "UTC Time":[],
    "RA":[],
    "Dec":[],
    "Theta":[],
    "Phi":[],
    "T90":[],
    "Obsname":[]
}

for i in df.values:
    grb_name = i[1]
    astrosat_time = i[2]
    try:
        utc_time = i[3].replace(' ', 'T')
    except:
        continue
    ra = i[4]
    dec = i[5]
    theta = i[6]
    phi = i[7]
    t90 = i[8]

    obsname = ''
    for j in df3.values:
        if j[7]<utc_time<j[8] and len (j[0])==43:
            obsname += j[0] + ' '
            

    data["GRB Name"].append(grb_name)
    data["Astrosat Time"].append(astrosat_time)
    data["UTC Time"].append(utc_time)
    data["RA"].append(ra)
    data["Dec"].append(dec)
    data["Theta"].append(theta)
    data["Phi"].append(phi)
    data["T90"].append(t90)
    data["Obsname"].append(obsname)

final_df = pd.DataFrame(data)
final_df.to_csv('/home/czti/user_area/abhinav/detected_grbs.csv', index=False)

