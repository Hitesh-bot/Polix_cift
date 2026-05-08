import pandas as pd
import sqlite3

df = pd.read_csv('/home/hitesh/CIFT/magnetar.csv')
tt = df['Tstart'].values
tt = list(tt)
print(len(tt))

con = sqlite3.connect('/home/hitesh/CIFT/triggered_events.db')
cur = con.cursor()
cur.execute('SELECT triggertime_isot FROM triggered_searches')
result = cur.fetchall()
det_tt = [i[0] for i in result]
det_tt = [i for i in det_tt if type(i) == str]
print(len(det_tt))

for i in tt:
    if i not in det_tt:
        print(i)