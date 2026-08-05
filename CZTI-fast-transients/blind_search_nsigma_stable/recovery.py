import pandas as pd
import subprocess
from tqdm import tqdm

ORBIT_HANDLER: str = "/home/hitesh/CIFT/CZTI-fast-transients/blind_search/OrbitHandler.py"

df = pd.read_csv("/home/hitesh/CIFT/magnetar_nicer.csv")
obsnames = df['Tstart'].values
obsnames_old = list(obsnames)
obsnames_new = []
for i in obsnames_old:
    if i != 'Not Found':
        obsname = i.split()
        obsnames_new.extend(obsname)

def process(triggertime):
    command = ["python", ORBIT_HANDLER, "--triggertime", triggertime]
    subprocess.run(command)

result =list(tqdm(map(process, obsnames_new), total=len(obsnames_new)))