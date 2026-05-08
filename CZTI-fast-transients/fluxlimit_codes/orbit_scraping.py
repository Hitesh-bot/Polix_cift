import pandas as pd
from get_orbits import find_orbits

table_grb = pd.read_html("https://astrosat.iucaa.in/czti/grb")
dftable = table_grb[0]

# dftable = dftable.dropna()
grb_names = [i for i in dftable[1][1:] if type(i) == str]
astrosat_time = [i for i in dftable[2][1:] if type(i) == str]
utc_time = [i.replace(' ', 'T') for i in dftable[3][1:] if type(i) == str]
obsnames = []

for i in range(len(utc_time)):
    try:
        obsname, _ = find_orbits(utc_time[i], "/home/czti/user_area/abhinav/", False)
        obsnames.append((" ").join(list(obsname)))
    except:
        obsnames.append("Not Found")
data = {"GRB Name": grb_names, "Astrosat Time": astrosat_time, "UTC Time": utc_time, "Obsname": obsnames}
df = pd.DataFrame(data)
df.to_csv("detected_grbs.csv", index=False)
# dftable = (table_dqr[0])
# print(type(dftable[3][1]))
# dftable = table_dqr[0]
# dftable = dftable.dropna()
# dftable = dftable[dftable["Folder"].str.len() == 43]
# dftable = dftable.reset_index(drop=True)
# dftable = dftable[~dftable["Folder"].str.contains("test")]
# dftable = dftable.reset_index(drop=True)
