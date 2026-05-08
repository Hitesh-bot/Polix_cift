#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Mon Jul  1 15:42:35 2019

@author: adt
"""

import sqlite3
import numpy as np
import os
import csv

conn = sqlite3.connect('../motherload') 

c=conn.cursor()
c1 = conn.cursor()
c2 = conn.cursor()


def get_subevent_data(filename):
    c1.execute("""select events from superevents where superid in ('"""+filename+"""')""")
    event_ids = (c1.fetchall())
    event_idstr=event_ids[0][0].split(",")
#    print(event_idstr)
    significance=[]
    for event in event_idstr:
       c2.execute("""select significanceband0,significanceband1,significanceband2 from events where eventid in('"""+event+"""')""")
       significance.append(c2.fetchall())
   # print(significance)
    return significance,len(significance)

def get_superevent_data():
    c.execute("""select superid from superevents""")
    superevents=np.array(c.fetchall())[:,0]
    return superevents
def select_max_sign(significance,length):
    maximum = 0
    for x in range(length):
        
        try:
            max1=max(significance[x][0])
            if maximum<max1:
               maximum=max1
        except:
            continue;
    #print(maximum)
    if maximum<5:
        return 1
    else :
        return 0


def update_tag(filename):
    c1.execute("""update superevents set status='BOGUS' where superid in('"""+filename+"""')""")

def csv_rb(superids):
    sids=[]
    filename='../interface/static/pdffiles/'
    for sevent in superids:
        with open(filename+sevent+'/statfile.csv') as csv_file:
            csv_reader=csv.reader(csv_file,delimiter=',')
            for row in csv_reader:
                if row[1]=='czti' and row[2] == '0.1' and row[4]<200:
                    sids.append(sevent)
                    
                else:
                    continue
            
    return(sids)
'''------------------------------------------------------------------------------------------------------'''
superevents=get_superevent_data()
print(superevents)
for i in range(len(superevents)):
    significance,length = get_subevent_data(superevents[i])
    t = select_max_sign(significance,length)
    if t is 1:
       update_tag(superevents[i])
    else :
       continue



sids=csv_rb(superevents)
for sid in sids:
    update_tag(sid)
    
    
conn.commit()
conn.close()