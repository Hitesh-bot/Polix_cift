from flask import Flask, render_template, request, redirect, url_for
from flask import send_file,send_from_directory
import sqlite3, os
import glob
import numpy as np
import pandas as pd
from astropy.table import Table
from astropy.time import Time, TimeDelta
import subprocess
import sys
import subprocess
from werkzeug.serving import WSGIRequestHandler
import astrosat_time

from astropy.time import Time, TimeDelta
import logging
import json
import re






def check_data(nature,outname,ra,dec,byf,rfreq,fwhm,rflux):
    if outname=="" or ra=="" or dec=="" or nature=="":
        return("Check values for Outname or RA or Dec")
    if (nature=="FRB" and (rfreq=="" or fwhm=="" or rflux=="" or rfreq==None or fwhm==None or rflux==None)):
        return("FRB needs rfreq, fwhm and rflux!")
    if (nature=="EMGW" and (byf=="" or byf==None)):
        return("GW needs Baystar file!")
    return(1)


from get_stats import getStats
import json

app = Flask(__name__)
app.config['SERVER_NAME'] = None

dbPath = '/home/czti/grb_search/motherload'
# dbPath = '/Users/arhaan/Desktop/Projects/isurp/CZTI-fast-transients/grb_search/motherload'




def start_ngrok():
    from pyngrok import ngrok

    url = ngrok.connect(5021)
    print(' * Tunnel URL:', url)

app = Flask(__name__, instance_path="/home/czti/transient_search/")
app.config['SERVER_NAME'] = None

def init_db():

	mdb = sqlite3.connect(dbPath)
	cur=mdb.cursor()
	cur.execute(""" 
		CREATE TABLE IF NOT EXISTS saved_superevents (
		superid text PRIMARY KEY,
		triggertime real,
		triggers text,
		events text,
		obsid text,
		t90_czt real,
		t90_veto real,
		status text
		);
		""")
	cur.execute("""CREATE TABLE IF NOT EXISTS diagnostics (
		eventid text PRIMARY KEY,
		triggertime real, 
		obsid text, 
		orbit text, 
		binning real,
		method text, 
		rankb0Q0 real,rankb0Q1 real, rankb0Q2 real, rankb0Q3 real, 
		rankb1Q0 real,rankb1Q1 real, rankb1Q2 real, rankb1Q3 real, 
		rankb2Q0 real,rankb2Q1 real, rankb2Q2 real, rankb2Q3 real);""")
	cols=cur.execute("PRAGMA table_info (superevents)").fetchall()
	if (len(cols)==5):
		cur.execute("ALTER TABLE superevents ADD COLUMN status text")
	mdb.commit()
	return mdb

def fetch_superevent_data(superid):
	try:
		txtf = open('/home/czti/grb_search/interface/static/pdffiles/'+superid+'/stats.txt','r').readlines()
		bestbin = float(txtf[2].split()[1])
		statcsv = Table.read('/home/czti/grb_search/interface/static/pdffiles/'+superid+'/statfile.csv')
		statcsv = statcsv[statcsv['binning size'] == bestbin]
		if(bestbin == 0.1):
			t90_czt = np.array(np.round(statcsv['t90'],2))[0]
			t90_veto = -100
		else:
			t90_czt =  np.array(np.round(statcsv[statcsv['lctype']=='czti']['t90'],2))[0]
			t90_veto = np.array(np.round(statcsv[statcsv['lctype']=='veto']['t90'],2))[0]
	except:
		txtf = []
		bestbin = 1.0	
		t90_czt = -100
		t90_veto = -100
	return txtf, bestbin, t90_czt, t90_veto

def calc_rank(lc,time,ttime):
    ttime=float(ttime)
    # print(ttime)
    x=time[0]
    for t in time:
        if t<ttime:
            x=t
    ind=np.where((time==x))[0][0]
    lc_ind=lc.argsort()[:][::-1]
    rank=int((np.where(lc_ind==ind))[0][0])+1
    return(rank)

def calc_rate(lc,time,ttime,cutoff):
    ttime=float(ttime)
    x=time[0]
    for t in time:
        if t<ttime:
            x=t
    ind=np.where((time==x))[0][0]
    rate=lc[ind]-cutoff
    return rate


def get_cutoffs(mdb,obsid,method,cz,tbin):
    cur=mdb.cursor()
    sql=""" SELECT  cutb0Q0, cutb0Q1, cutb0Q2, cutb0Q3, cutb1Q0, cutb1Q1, cutb1Q2, cutb1Q3,cutb2Q0, cutb2Q1, cutb2Q2, cutb2Q3 from cutoffs where obsid is ('"""+obsid+"""') AND binning is """+str(tbin)+""" AND method is ('"""+method+"""_"""+cz+"""') AND cz is ('"""+cz+"""')"""
    cur.execute(sql)
    cutoffs=cur.fetchall()
    mdb.commit()
    return cutoffs

def add_czti_event(mdb,event):
    sql='''INSERT OR IGNORE INTO diagnostics (eventid,triggertime,obsid,orbit,binning,rankb0Q0,rankb0Q1,rankb0Q2,rankb0Q3, rankb1Q0,rankb1Q1,rankb1Q2,rankb1Q3,rankb2Q0,rankb2Q1,rankb2Q2,rankb2Q3) VALUES(?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)'''
    cur=mdb.cursor()
    cur.execute(sql,event)
    mdb.commit()
    return cur.lastrowid

def add_veto_event(mdb,event):
    sql='''INSERT OR IGNORE INTO diagnostics (eventid,triggertime,obsid,orbit,binning,rankb0Q0,rankb0Q1,rankb0Q2,rankb0Q3) VALUES(?,?,?,?,?,?,?,?,?)'''
    cur=mdb.cursor()
    cur.execute(sql,event)
    mdb.commit()
    return cur.lastrowid
###################################################################################################################



@app.route('/')
@app.route('/home', methods=['POST','GET'])
def home():

	mdb=init_db()
	cur=mdb.cursor()
	cur.execute("SELECT status from statuslist")
	statlist=cur.fetchall()
	#print(statlist)
	if request.method == 'POST':
		if (request.form["action"]=="Submit"):
			sdate = request.form["startdate"]
			sdate_astrosat=astrosat_time.isot_to_astrosat(sdate+"T00:00:00")
			# sf=sdate[:4]+sdate[5:7]+sdate[-2:]
			edate = request.form['enddate']
			edate_astrosat=astrosat_time.isot_to_astrosat(edate+"T23:59:59")
			# ef=edate[:4]+edate[5:7]+edate[-2:]		
			evttype = request.form['evttype']
			return(redirect(url_for('scan_superevents',sdate=sdate_astrosat,edate=edate_astrosat,evttype=evttype)))
		if (request.form["action"]=="Get_Diagnostics"):
			return redirect(url_for('get_diagnostics'))
	stats = getStats(Time(Time.now()-TimeDelta(60*60*24*15, format='sec'), format='isot'), Time.now())
	return render_template('homepage.html',statlist=statlist, statistics=stats)





@app.route('/scan_superevents?sdate=<sdate>&edate=<edate>&evttype=<evttype>', methods = ['POST', 'GET'])
def scan_superevents(sdate,edate,evttype):

	#connect to database
	mdb = init_db()
	cur = mdb.cursor()
	# newedate = str(int(edate) + 1)

	if(evttype == 'none'):
		cur.execute(" SELECT * FROM superevents WHERE triggertime BETWEEN '"+sdate+"' AND '"+edate+"' AND status IS NULL ORDER BY triggertime ;")
	elif(evttype == 'all'):
		cur.execute(" SELECT * FROM superevents WHERE triggertime BETWEEN '"+sdate+"' AND '"+edate+"' ORDER BY triggertime")
	else:
		cur.execute("SELECT id FROM statuslist WHERE status='"+evttype+"'")
		statid=str(np.array(cur.fetchall()[0])[0])
		cur.execute(" SELECT * FROM superevents WHERE triggertime BETWEEN '"+sdate+"' AND '"+edate+"' AND status LIKE '%"+statid+"%' ORDER BY triggertime; ")
	sevents = np.array(cur.fetchall())
	superevents = []
	for se in sevents:
		superid = se[0]
		txtf, bestbin, t90_czt, t90_veto = fetch_superevent_data(superid)
		snapcztpath = 'pdffiles/'+se[0]+'/snap_czti_'+str(se[1])+'_'+str(bestbin)+'_.png'
		snapvetopath = 'pdffiles/'+se[0]+'/snap_veto_'+str(se[1])+'_'+str(bestbin)+'_.png'
		try:
			notices = eval(txtf[-1][8:])
		except:
			notices = []
		line = {'superid':se[0],'triggertime':se[1],'numevents':len(se[3].split(',')),'snapczt':snapcztpath,
				'snapveto':snapvetopath,'stattxt':txtf,'t90czt':t90_czt,'t90veto':t90_veto, 'notices': notices}
		superevents.append(line)
		#print(superid)
	
	##check if status column exists in superevents table, if not add
	if(request.method == 'POST'):
		res = request.form.getlist('Discard')
		#print(res)
		for sid in res:
			#print(sid)
			cur.execute("SELECT * FROM superevents WHERE superid = '"+sid+"';")
			#print(cur.fetchall())
			cur.execute("UPDATE superevents SET status = '1' WHERE superid = '"+sid+"'")
			#cur.execute("SELECT status FROM superevents WHERE superid = '"+sid+"';")
			#print(cur.fetchall())
			mdb.commit()
		return redirect(url_for('scan_superevents',sdate=sdate,edate=edate,evttype=evttype))
		
	return render_template('scantest2.html',sdate=sdate,edate=edate,superevents=superevents)

@app.route('/add_tag',methods=['POST','GET'])
def add_tag():
	mdb = sqlite3.connect(dbPath)
	cur = mdb.cursor()
	cur.execute("SELECT id,status from statuslist")
	statlist=cur.fetchall()
	
	if request.method=='POST':
		newtag=request.form['tagname']
		for item in statlist:
			if newtag==item[1]:
				return("ALREADY THERE YOU IDIOT!")
		cur.execute("""INSERT INTO statuslist (status) VALUES ('"""+newtag+"""')""")
		mdb.commit()
		return render_template('add_tag.html',statlist=statlist)

	return render_template('add_tag.html',statlist=statlist)


@app.route('/process_data',methods=['POST', 'GET'])
def process_data():
    level2_direcs=[os.path.basename(x) for x in sorted(glob.glob('/home/czti/grb_search/data/level2/*'))]
    if request.method=='POST':
        res = request.form.getlist('direcs')
        line=('$'.join(res))
        return redirect(url_for('process_start',direcs=line))
    #if (len(level2_direcs)==0):
    #	return("NO DIRECTORIES TO PROCESS! DOWNLOAD !")
    #else:
    return(render_template('process_data.html',level2_direcs=level2_direcs))

@app.route('/process_start_<direcs>',methods=['POST','GET'])
def process_start(direcs):
    direc_list=direcs.split("$")
    line1s=[]
    for directory in direc_list:
        line1=['python','/home/grb_search/new_scripts/find_grbs.py',directory]
        line2=['python','/home/grb_search/new_scripts/all_plot.py',directory]
        line1s.append(" ".join(line1))
        line1s.append(" ".join(line2))
    if (request.method=='POST'):
        for directory in direc_list:
            line1=['python2','new_scripts/find_grbs.py',directory]
            line2=['python2','new_scripts/all_plot.py',directory]
            num1=subprocess.call(args=line1,cwd='/home/grb_search/')
            num2=subprocess.call(args=line2,cwd='/home/grb_search/')
        return("Processing of the following directories is done. Please check if the files have been moved from the level2 directory. "+direcs+"	You can check on the scanning page for the detected events.")

    return(render_template('process_start.html',cmd=line1s))


@app.route('/inspect_<superevent_id>',methods=['POST', 'GET'])
def inspect(superevent_id):

	mdb = sqlite3.connect(dbPath)
	cur = mdb.cursor()
	cur.execute("SELECT id,status from statuslist")
	statlist=np.asarray(cur.fetchall())
	superevent = np.array(cur.execute("SELECT * FROM superevents WHERE superid = '"+superevent_id+"'").fetchall())[0]
	events = superevent[3].split(',')
	try:
		preid=np.array(cur.execute("SELECT superid,triggertime FROM superevents WHERE triggertime<"+str(superevent[1])+" AND status IS NULL ORDER BY triggertime DESC ").fetchall())[0][0]
	except:
		preid=[]
	#print(preid)
	try:
		postid=np.array(cur.execute("SELECT superid,triggertime FROM superevents WHERE triggertime>"+str(superevent[1])+" AND status IS NULL ORDER BY triggertime ").fetchall())[0][0]
	except:
		postid=[]
	#print(postid)
	eventlist = np.array(cur.execute("SELECT * FROM events WHERE eventid IN ('"+"','".join(events)+"')").fetchall())
	superdir = '/home/czti/grb_search/interface/static/pdffiles/'+superevent_id+'/'
	if (request.method=='POST'):
			#print ("1")
			if(request.form['action'] == 'Save'):
				sid = request.form['Superid']
				#sid_ind = np.where(sevents[:,0] == sid)[0][0]
				#call_function_to_save_in_mdb_savetable
				evttype=request.form.getlist('add_tag')
				
				eid=''
				for evt in evttype:
					#print(evt)
					eid=eid+evt
				print(eid)
				cur.execute("UPDATE superevents SET status = '"+eid+"' WHERE superid = '"+sid+"'")
				line=np.array(cur.execute("SELECT superid,triggertime,triggers,events,obsid FROM superevents where superid= '"+sid+"'").fetchall())[0]
			 	# line=np.array(cur.execute("SELECT superid,triggertime,triggers,events,obsid FROM superevents where superid= '"+sid+"'").fetchall())[0]
				print(line)
				txtf, bestbin, t90_czt, t90_veto = fetch_superevent_data(sid)	
				newline=[t90_czt,t90_veto,eid]
				line = np.concatenate([line,newline])
				print (line)
				cur.execute("""INSERT OR IGNORE INTO saved_superevents (superid, triggertime, triggers, events, obsid, t90_czt, t90_veto, status) VALUES (?,?,?,?,?,?,?,?) """ , line)
				mdb.commit()
				if len(postid)==0:
					return("No more unchecked Super Ids! Yay!")
				else:
					return redirect(url_for('inspect',superevent_id = postid))
				
			elif(request.form['action'] == 'Discard'):
				sid = request.form['Superid']
				cur.execute("UPDATE superevents SET status = '1' WHERE superid = '"+sid+"'")
				mdb.commit()
				if len(postid)==0:
					return("No more unchecked Super Ids! Yay!")
				else:
					return redirect(url_for('inspect',superevent_id = postid))
			elif(request.form['action'] == 'Previous'):
				if len(preid)==0:
					return("No more unchecked Super Ids! Yay!")
				else:
					return redirect(url_for('inspect',superevent_id = preid))
			elif(request.form['action'] == 'Next'):
				if len(postid)==0:
					return("No more unchecked Super Ids! Yay!")
				else:
					return redirect(url_for('inspect',superevent_id = postid))
	try:
		txtf, bestbin, t90_czt, t90_veto = fetch_superevent_data(superevent_id)
		snaps = [superdir+'snap_czti_'+str(superevent[1])+'_0.1_.png',superdir+'snap_czti_'+str(superevent[1])+'_1.0_.png',
				superdir+'snap_czti_'+str(superevent[1])+'_10.0_.png',superdir+'snap_veto_'+str(superevent[1])+'_1.0_.png',
				superdir+'snap_veto_'+str(superevent[1])+'_10.0_.png']
		pdfs_czti = [superdir+str(superevent[1])+'_0.1_lightcurves_czti.pdf',superdir+str(superevent[1])+'_1.0_lightcurves_czti.pdf',
					 superdir+str(superevent[1])+'_10.0_lightcurves_czti.pdf']
		pdfs_veto = [superdir+str(superevent[1])+'_1.0_lightcurves_veto.pdf',superdir+str(superevent[1])+'_10.0_lightcurves_veto.pdf']
		pdfs = np.concatenate([pdfs_czti,pdfs_veto])
		for x,snap in enumerate(snaps):
			snaps[x] = os.path.basename(snap)
		for x,pdf in enumerate(pdfs):
			pdfs[x] = os.path.basename(pdf)
		imgs = zip(snaps, pdfs)
		statcsv = pd.read_csv(superdir+'statfile.csv')
		statcsv['bg'] = np.round(statcsv['bg'],2)
		statcsv['	rate'] = np.round(statcsv['rate'],2)
		statcsv['counts'] = np.round(statcsv['counts'],2)
		statcsv['t90'] = np.round(statcsv['t90'],2)
		orbit=statcsv['orbit'][0]
		statcsv = np.array(statcsv)
		ttime=float(superevent_id[1:])
		UTC=astrosat_time.astrosat_to_isot(ttime)
		pd.set_option('display.max_colwidth', -1)
		try:
			notices = eval(txtf[-1][8:])
		except:
			notices = [('Not queried')]
		line = {'superid':superevent_id, 'triggers':superevent[2], 'obsid':superevent[4], 'status':superevent[5],
				'stattxt':txtf, 'statcsv':statcsv, 'imgs':imgs, 'eventlist':eventlist,'UTC':UTC,'notices': notices}
	except:
		return "No data available! Check manually"
	
	return render_template('inspecttest.html', data=line,statlist=statlist)



########DIAGNOSTICS##########

@app.route('/get_diagnostics?', methods =['POST', 'GET'])
def get_diagnostics():
    UTC="0"
    if (request.method=='POST'):
        if (request.form['action']=="get_UTC"):
            try:
                ttime=request.form['ttime']
                UTC=astrosat_time.astrosat_to_isot(ttime)
            except:
                UTC="ENTER APPROPRIATE TIME!"
                return render_template('get_diagnostics.html', UTC=UTC)
        if request.form['action']=="diagnostics":
            ttime=request.form['ttime']
            obsid=request.form['obsid']
            orbit=request.form['orbit']
            # print(ttime)
            # print(orbit)
            # print(obsid)
            return redirect(url_for('diagnostics',ttime=ttime,obsid=obsid,orbit=orbit))
    return render_template('get_diagnostics.html',UTC=UTC)


@app.route('/diagnostics?ttime=<ttime>?obsid=<obsid>?orbit=<orbit>', methods = ['POST','GET'])
def diagnostics(ttime,obsid,orbit):
    orbit=orbit+"_V1.0"
    mdb=init_db()
    lcpath='/mnt/nas2_czti/czti/local_level2/'+obsid+'/czti/orbit/'
    tbins=[0.1,1.0,10.0]
    for tbin in tbins:
        ranks_all,time,lc_all,mask_all=[],[],[],[]
        for band in range(3):
            ranks_band,lc_band,mask_band=[],[],[]
            for quad in range(4):
                tbl=Table.read(lcpath+orbit+'/'+orbit+'_'+str(tbin)+'_'+str(band)+'_Q'+str(quad)+'_detrended.fits')
                lc_quad=np.array(tbl['countrate'])
                lc_band.append(np.array(tbl['countrate']))
                time=np.array(tbl['time'])
                mask_all.append(np.array(tbl['mask']))
                ranks_band.append(calc_rank(lc_quad,time,ttime))
            
            ranks_all.append(ranks_band)
        # print(ranks_all)
        eventid='AZT_'+orbit+'_'+str(tbin)+'_'+str(ttime)    
        event=[eventid,ttime,obsid,orbit,tbin,ranks_all[0][0],ranks_all[0][1],ranks_all[0][2],ranks_all[0][3],ranks_all[1][0],ranks_all[1][1],ranks_all[1][2],ranks_all[1][3],ranks_all[2][0],ranks_all[2][1],ranks_all[2][2],ranks_all[2][3]]
        # print(event)
        lastrowid=add_czti_event(mdb,event)
   
    for tbin in tbins[1:]:
        ranks_all,time,lc_all,mask_all=[],[],[],[]
        for quad in range(4):
            try:
                tbl=Table.read(lcpath+orbit+'/'+orbit+'_veto_'+str(tbin)+'_Q'+str(quad)+'_detrended.fits')
                lc_quad=np.array(tbl['vetocounts'])
                time=np.array(tbl['time'])
                ranks_all.append(calc_rank(lc_quad,time,ttime))
            except:
                print("No detrended FITS File found for orbit:"+orbit+str(tbin))
        eventid='AVT_'+orbit+'_'+str(tbin)+'_'+str(ttime)
        # print(ranks_all)
        event=[eventid,ttime,obsid,orbit,tbin,ranks_all[0],ranks_all[1],ranks_all[2],ranks_all[3]]
        lastrowid=add_veto_event(mdb,event)
    
    methods=['cumsum','nsigma']
    for method in methods:
        for tbin in tbins:
            cutoffs=get_cutoffs(mdb,obsid,method,'czti',tbin)
            ranks_all,time,lc_all,mask_all=[],[],[],[]
            for band in range(3):
                ranks_band,lc_band,mask_band=[],[],[]
                for quad in range(4):
                    tbl=Table.read(lcpath+orbit+'/'+orbit+'_'+str(tbin)+'_'+str(band)+'_Q'+str(quad)+'_detrended.fits')
                    lc_quad=np.array(tbl['countrate'])
                    lc_band.append(np.array(tbl['countrate']))
                    time=np.array(tbl['time'])
                    cutoff=cutoffs[0][band*4 +quad]
                    ranks_band.append(calc_rate(lc_quad,time,ttime,cutoff))
                ranks_all.append(ranks_band)
            if method=='cumsum':
                eventid='AZC_'+orbit+'_'+str(tbin)+'_'+str(ttime)
            else:
                eventid='AZN_'+orbit+'_'+str(tbin)+'_'+str(ttime)
            ranks_all=np.round(ranks_all,2)
            event=[eventid,ttime,obsid,orbit,tbin,ranks_all[0][0],ranks_all[0][1],ranks_all[0][2],ranks_all[0][3],ranks_all[1][0],ranks_all[1][1],ranks_all[1][2],ranks_all[1][3],ranks_all[2][0],ranks_all[2][1],ranks_all[2][2],ranks_all[2][3]]
            # print(event)
            lastrowid=add_czti_event(mdb,event)
        
    for method in methods:
        for tbin in tbins[1:]:
            cutoffs=get_cutoffs(mdb,obsid,method,'veto',tbin)[0]
            ranks_all,time,lc_all,mask_all=[],[],[],[]
            for quad in range(4):
                try:
                    tbl=Table.read(lcpath+orbit+'/'+orbit+'_veto_'+str(tbin)+'_Q'+str(quad)+'_detrended.fits')
                    lc_quad=np.array(tbl['vetocounts'])
                    time=np.array(tbl['time'])
                    ranks_all.append(calc_rate(lc_quad,time,ttime,cutoffs[quad]))
                except:
                    print("No detrended FITS File found for orbit:"+orbit+str(tbin))
            if method=='cumsum':
                eventid='AVC_'+orbit+'_'+str(tbin)+'_'+str(ttime)
            else:
                eventid='AVN_'+orbit+'_'+str(tbin)+'_'+str(ttime)
            ranks_all=np.round(ranks_all,2)
            event=[eventid,ttime,obsid,orbit,tbin,ranks_all[0],ranks_all[1],ranks_all[2],ranks_all[3]]
            # print(event)
            lastrowid=add_veto_event(mdb,event)
        
    mdb.commit()

    mdb = sqlite3.connect(dbPath)

    cur=mdb.cursor()
    cur.execute(""" SELECT obsidtxt FROM cutoffs where obsid in ('"""+obsid+"""')""")
    cutoff_events=np.array(cur.fetchall())[:,0]
    cur.execute("""SELECT * from cutoffs where obsid in('"""+obsid+"""')""")
    cutoff_eventlist=cur.fetchall()

    cur=mdb.cursor()
    cur.execute("""SELECT eventid FROM diagnostics WHERE triggertime in('"""+str(ttime)+"""')""")
    events=tuple(np.array(cur.fetchall())[:,0])
    # print(events)
    eventlist=tuple(cur.execute("""SELECT * FROM diagnostics WHERE eventid in('"""+"""','""".join(events)+"""')""").fetchall())
    # print(eventlist)
    #try:
    data={'obsid':obsid, 'eventlist':eventlist,'ttime':ttime,'events':events,'cutoff_events':cutoff_events,'cutoff_eventlist':cutoff_eventlist}
    # except:
    #     return"No data available, check manually"
    #print(data)
    return render_template('diagnostics.html',data=data)

motherload_path = '/home/czti/transient_search/'

@app.route('/search?cmnd1=<cmnd1>&cmnd2=<cmnd2>&outname=<outname>&ra=<ra>&dec=<dec>&ttime=<ttime>&nature=<nature>&byf=<byf>&rfreq=<rfreq>&fwhm=<fwhm>&rflux=<rflux>',methods=['POST','GET'])
def trigsearch(cmnd1,cmnd2,outname,ra,dec,ttime,nature,byf,rfreq,fwhm,rflux):
    cmnd2=cmnd2.replace('-','/')
    line=[cmnd1,cmnd2,outname,ra,dec,ttime,nature]
    new_line=line[2:]
    if byf!='?':
        line.append("--baystar_file")
        line.append(byf)
        new_line.append(byf)
    else:
        new_line.append(None)

    if rfreq!="?":
        line.append("--rfreq")
        line.append(rfreq)
        new_line.append(rfreq)
    else:
        new_line.append(None)

    if fwhm!="?":
        line.append("--fwhm")
        line.append(fwhm)
        new_line.append(fwhm)

    else:
        new_line.append(None)

    if rflux!="?":
        line.append("--rflux")
        line.append(rflux)
        new_line.append(rflux)
    else:
        new_line.append(None)
    print(line)
    print(new_line)

    if request.method=='POST':
        print(line)
        print(new_line)
        mdb = sqlite3.connect(f'{motherload_path}/motherload')
        cur = mdb.cursor()
        sql="""INSERT OR IGNORE INTO trigger_events(trigger_id,ra,dec,ttime,nature,byf,rfreq,fwhm,rflux) VALUES (?,?,?,?,?,?,?,?,?)"""
        cur.execute(sql,new_line)
        mdb.commit()
        sql="""INSERT OR IGNORE INTO triggers(trigger_id) VALUES (?)"""
        cur.execute(sql,[new_line[0]])
        mdb.commit()
        num=subprocess.Popen(args=line)
        # 'Hello {0}!'.format('world','friend','there')
        os.system("python /home/czti/o3_work/CZTI-fast-transients/fluxlimit_codes/analysis_transient.py {0} {1} --ra {2} --dec {3} --nature {4} --code_dir '/home/czti/o3_work/CZTI-fast-transients/fluxlimit_codes/'".format(outname, ttime, ra, dec, nature))
        return(scanSpecific())
    return(render_template('trigsearch.html',cmnd=line))



@app.route('/bulk',methods=['POST','GET'])
def bulk():
    mdb = sqlite3.connect(f'{motherload_path}/motherload')
    cur = mdb.cursor()
    cur.execute("SELECT bulk_trigger_id from bulk_events")
    statlist=cur.fetchall()
    if request.method=='POST':
        if request.form['action']=='Submit':
            num=int(request.form['number'])
            print(num)
            number=""
            for i in range(1,num+1):
                number=number+str(i)
            return(redirect(url_for('bulkinput',number=number)))
        if request.form['action']=='bulkscan':
            bulk_id=request.form['bulk_scan']
            cur.execute("""SELECT trigger_events from bulk_events where bulk_trigger_id=('"""+bulk_id+"""')""")
            ids=cur.fetchall()[0][0].split(',')
            path="/home/czti/transient_search/"
            triggerevents=[]
            for item in ids:
                pdfs=glob.glob(path+item+"/Event_files/all_orbits/*.pdf")
                pdflist=[]
                for pdf in pdfs:
                    pdflist.append(os.path.basename(pdf))
                line=[]
                line.append(item)
                line.append(pdflist)
                triggerevents.append(line)
            return render_template('scan.html',triggerevents=triggerevents)
        if request.form['action']=='config':
            config_file=request.form['config_file']
            print(config_file)
            with open(config_file, 'r') as f:
                config = load(f,Loader=Loader)
            number=len(config['trigger_outnames'])
            checks=[]
            lines_new=[]
            erno=0
            li=''
            for i in range(number):
                line=[]
                line_new=[]
                outname=config['trigger_outnames'][i]
                li=li+outname+','
                ra=config['ra']
                dec=config['dec']
                ttime=Time(config['trigger_times'][i]).fits
                nature=config['nature']
                if nature=='EMGW':
                    byf=config['byf_names'][i]
                else:
                    byf=''
                if nature=='FRB':
                    rfreq=config['rfreqs'][i]
                    fwhm=config['fwhms'][i]
                    rflux=config['rflux'][i]
                else:
                    rfreq=''
                    fwhm=''
                    rflux=''
                flimits = config['flimits']
                check=check_data(nature,outname,ra,dec,byf,rfreq,fwhm,rflux)
                if check!=1:
                    line.append(check)
                    erno=+1
                if line==[]:
                    line=['python','/home/czti/fluxlimits_codes/analysis_transient.py',outname,ra,dec,str(ttime),nature,flimits]
                    line_new=line[2:]
                    if byf!='':
                        line.append("--baystar_file")
                        line.append(byf)
                        line_new.append(byf)
                    else:
                        line_new.append(None)

                    if rfreq!="":
                        line.append("--rfreq")
                        line.append(rfreq)
                        line_new.append(rfreq)
                    else:
                        line_new.append(None)

                    if fwhm!="":
                        line.append("--fwhm")
                        line.append(fwhm)
                        line_new.append(fwhm)
                    else:
                        line_new.append(None)

                    if rflux!="":
                        line.append("--rflux")
                        line.append(rflux)
                        line_new.append(rflux)
                    else:
                        line_new.append(None)
                    line.append("--limits")
                    line.append(flimits)

                checks.append(line)
                lines_new.append(line_new)
            if erno==0:
                bulk_name=[config['bulk_outname']]
                bulk_name.append(li[:-1])
                mdb = sqlite3.connect(f'{motherload_path}/motherload')
                cur = mdb.cursor()
                sql="""INSERT OR IGNORE INTO bulk_events(bulk_trigger_id,trigger_events) VALUES (?,?)"""
                print(sql)
                cur.execute(sql,bulk_name)
                mdb.commit()
                for i,item in enumerate(checks):
                    print(item)
                    print(lines_new[i])
                    sql="""INSERT OR IGNORE INTO trigger_events(trigger_id,ra,dec,ttime,nature,byf,rfreq,fwhm,rflux) VALUES (?,?,?,?,?,?,?,?,?)"""
                    print(sql)
                    cur.execute(sql,lines_new[i])
                    mdb.commit()
                    sql="""INSERT OR IGNORE INTO triggers(trigger_id) VALUES (?)"""
                    print(sql)
                    print(lines_new[i][0])
                    cur.execute(sql,[lines_new[i][0]])
                    mdb.commit()
                    num=subprocess.call(args=item)
                return("Bulk trigger search is done")
            else:
                return(str(checks))
            #print("In config")
            #number=np.linspace(1,num,num=num).tolist()
            #number=(map(str,number))
            # print(number)
            
    return render_template('bulk.html',bulk_ids=statlist)



@app.route('/triggeredsearch', methods=['POST','GET'])
def trighome():
    if(request.method == 'POST'):
        if (request.form['action'] == 'Submit'):
            frmat=request.form['timeformat']
            if frmat=='AstroSat':
                time0 = '2010-01-01T00:00:00'
                t0 = Time(time0,format='isot',scale='utc')
                ttime=request.form['ttime']
                time = float(ttime)
                dt = TimeDelta(time, format='sec')
                time = t0 + dt
            if frmat=='iso':
                tdate=request.form['tdate']
                ttime=request.form['ttime']
                time=tdate+" "+ttime
                try:
                    time=Time(time)
                except:
                    return("Enter time in appropriate format!")

            outname=request.form["outname"]
            ra=request.form['ra']
            dec=request.form['dec']
            nature=request.form['nature']
            byf=request.form['bayestar_file']
            rfreq=request.form['rfreq']
            fwhm=request.form['fwhm']
            rflux=request.form['rflux']

            check=check_data(nature,outname,ra,dec,byf,rfreq,fwhm,rflux)
            if check!=1:
                return(check)
            if byf=='':
                byf='?'
            if rfreq=='':
                rfreq='?'
            if fwhm=='':
                fwhm='?'
            if rflux=='':
                rflux='?'
            #num=subprocess.call(args=line)
            path1='/home/czti/fluxlimits_codes/analysis_transient.py'
            path2=path1.replace('/','-')
            return redirect(url_for('trigsearch',cmnd1='python',cmnd2=path2,outname=outname,ra=ra,dec=dec,ttime=str(time.fits)[:-4],nature=nature,byf=byf,rfreq=rfreq,fwhm=fwhm,rflux=rflux))
    return(render_template('triggeredsearchhomepage.html'))



@app.route('/scan',methods=['POST','GET'])
def scan():
    mdb = sqlite3.connect(f'{motherload_path}/motherload')
    cur = mdb.cursor()
    # app.logger.info(cur.execute("PRAGMA database_list"))
    cur.execute("DELETE from triggers")
    new_triggers = [ 'CALETSGR','FRB20221128A','GRB220408B','GRB221009A_1','GRB221206B','ZTF22aahgvlx','FRB180204','FRB_UNC','GRB220426A','GRB221009A_2','GRB230102A','FRB20220912A','GRB20240107.19','GRB220514A','GRB221202A','GRB230104A','SGR2022','FRB20221118','GRB220408A','GRB220831A','GRB221202B','GRB230111A' ]
    os.chdir('/home/czti/transient_search')
    newest_triggers = [name for name in os.listdir(".") if os.path.isdir(name)]
    for item in newest_triggers:
        cur.execute("INSERT or IGNORE into triggers(trigger_id) VALUES(?)", (item,))
    
    
    cur.execute("SELECT trigger_id from triggers")
    statlist=cur.fetchall()
    path="/home/czti/transient_search/"
    triggerevents=[]
    for item in statlist:
        pdfs=glob.glob(path+item[0]+"/Event_files/all_orbits/*.pdf")
        pdflist=[]
        for pdf in pdfs:
            pdflist.append(os.path.basename(pdf))
        line=[]
        line.append(item[0])
        line.append(pdflist)
        triggerevents.append(line)
    print(len(triggerevents))
    return render_template('scan.html',triggerevents=triggerevents)



@app.route('/view_pdf?filepath=<filepath>?pdfname=<pdfname>',methods=['POST','GET'])
def view_pdf(filepath,pdfname):
    path=filepath+"/Event_files/all_orbits/"+pdfname
    try:
        return(send_from_directory(os.path.join(app.instance_path,''),path))
    except:
        return (path)


@app.route('/view_stats?filename=<filename>',methods=['POST','GET'])
def view_stats(filename):
    
    path = filename+'/'+filename+'_Angles'+'.txt'

    try:
        return(send_from_directory(os.path.join(app.instance_path,''),path))
    except:
        return(path)


import matplotlib
matplotlib.use('Agg')
from matplotlib.gridspec import GridSpec
import numpy as np
import matplotlib.pyplot as plt
from astropy.io import fits
from matplotlib.backends.backend_pdf import PdfPages

import argparse
from yaml import load, Loader
def resample(image, pixsize):
    """
    Take a 128 x 128 pixel image, and rebin it such that
    new pixels = pixsize x pixsize old pixels
    """
    assert pixsize in [1, 2, 4, 8, 16] # return error and exit otherwise
    imsize = int(128/pixsize)
    newimage = np.zeros((imsize, imsize))
    for xn, x in enumerate(np.arange(0, 128, pixsize)):
        for yn, y in enumerate(np.arange(0, 128, pixsize)):
            newimage[xn, yn] = np.nansum(image[x:x+pixsize, y:y+pixsize]) # Nansum is important as sum of masked array can be nan
    return newimage


# def plot_binned_dph(fig,ax,ax_title,image,pixbin,colormap):
   
 
#     im = ax.imshow(resample(image,pixbin),cmap=colormap, interpolation='none')
#     ax.set_title(ax_title,fontsize=8)
#     ax.set_xlim(-1,128/pixbin - 0.5)
#     ax.axvline(x=-0.75,ymin=0,ymax=64,linewidth=5,color='k')
#     ax.spines['left'].set_position(('data',-0.5))
#     ax.set_yticklabels([])
#     ax.xaxis.set_ticks(np.arange(0,128/pixbin,16/pixbin))
#     ax.set_xticklabels(np.arange(0,128,16))
#     cb = fig.colorbar(im,ax=ax,cmap=colormap, fraction=0.046, pad=0.04)
#     cb.ax.tick_params(labelsize=8)

#     return 0

# def evt2image(infile, tstart, tend, e_low, e_high):
#     hdu = fits.open(infile)
#     pixel_edges = np.arange(-0.5, 63.6)

#     # e_low = 200 # Energy cut lower bound 
#     # e_high = 2000 # Energy cut upper bound

#     data = hdu[1].data[np.where( (hdu[1].data['Time'] >= tstart) & (hdu[1].data['Time'] <= tend) )]
#     sel = (data['energy'] > e_low) & (data['energy'] < e_high)
#     data = data[sel]
#     im1 = np.histogram2d(data['detx'], data['dety'], bins=(pixel_edges, pixel_edges))
#     im1 = np.transpose(im1[0])
#     data = hdu[2].data[np.where( (hdu[2].data['Time'] >= tstart) & (hdu[2].data['Time'] <= tend) )]
#     sel = (data['energy'] > e_low) & (data['energy'] < e_high)
#     data = data[sel]
#     im2 = np.histogram2d(data['detx'], data['dety'], bins=(pixel_edges, pixel_edges))
#     im2 = np.transpose(im2[0])
#     data = hdu[3].data[np.where( (hdu[3].data['Time'] >= tstart) & (hdu[3].data['Time'] <= tend) )]
#     sel = (data['energy'] > e_low) & (data['energy'] < e_high)
#     data = data[sel]
#     im3 = np.histogram2d(data['detx'], data['dety'], bins=(pixel_edges, pixel_edges))
#     im3 = np.transpose(im3[0])
#     data = hdu[4].data[np.where( (hdu[4].data['Time'] >= tstart) & (hdu[4].data['Time'] <= tend) )]
#     sel = (data['energy'] > e_low) & (data['energy'] < e_high)
#     data = data[sel]
#     im4 = np.histogram2d(data['detx'], data['dety'], bins=(pixel_edges, pixel_edges))
#     im4 = np.transpose(im4[0])

#     image = np.zeros((128,128))
#     image[0:64,0:64] = im4
#     image[0:64,64:128] = im3
#     image[64:128,0:64] = im1
#     image[64:128,64:128] = im2

#     image = np.flip(image,0)

#     # plt.imshow(image, origin="lower")
#     # plt.show()
#     return image

# def data_bkgd_image(infile, pre_tstart,pre_tend,grb_tstart,grb_tend,post_tstart,post_tend,e_low,e_high):
#     """
#     Creates source and background dph.
#     """

    


#     predph = evt2image(infile,pre_tstart,pre_tend,e_low,e_high)
#     grbdph = evt2image(infile,grb_tstart,grb_tend,e_low,e_high)
#     postdph = evt2image(infile,post_tstart,post_tend,e_low,e_high)

#     bkgddph = predph+postdph

#     # oneD_grbdph = grbdph.flatten()
#     # oneD_bkgddph = bkgddph.flatten()
#     t_src = grb_tend - grb_tstart
#     t_total = (pre_tend-pre_tstart)+(post_tend-post_tstart)

#     sourcedph = grbdph - bkgddph * t_src/t_total

#     return sourcedph




# def dphPlot():

#     with open("args.json") as data_file:
#         data = json.load(data_file)
#     infile = data['infile']['default']
#     config_file = data['config']['default']

#     with open(config_file, 'r') as f:
#         config = load(f, Loader=Loader)
    
    
#     # Window Times
#     pre_tstart = config['window']['pre_tstart']
#     pre_tend = config['window']['pre_tend']
#     grb_tstart = config['window']['grb_tstart']
#     grb_tend = config['window']['grb_tend']
#     post_tstart = config['window']['post_tstart']
#     post_tend = config['window']['post_tend']
    
#     # Time to specify as 'middle' of the burst
#     nominal_grb_time = 0.5*(grb_tstart+grb_tend)
    
#     # Get the DPH image
#     image = data_bkgd_image(infile, pre_tstart, pre_tend, grb_tstart,grb_tend, post_tstart, post_tend, config['dph']['emin'], config['dph']['emax'])
    
    
#     #DPH Plotting begins
#     plotfile = PdfPages(config['outname']['dph'])
    
#     fig = plt.figure(figsize=(6,6))
#     gs = GridSpec(nrows=2, ncols=2)
#     binnings = [1,4,8,16]
    
#     for i in range(4):
#         ax = plt.subplot(gs[i])
#         ax_title = f"{binnings[i]} Pixel Binning"
#         pixbin = binnings[i]
#         plot_binned_dph(fig, ax, ax_title, image, pixbin, 'viridis')
    
    
#     plt.text(0.5, 0.95, "Detector Plane Histogram", ha='center', va='top', transform=fig.transFigure)
#     plt.text(0.5, 0.9, f"at time {nominal_grb_time:2.2f}", ha='center', va='bottom', transform=fig.transFigure)
#     plotfile.savefig()
#     plotfile.close()


    # #DPH Plotting ends
    # pdf2jpeg(config['outname']['dph'], '{0}.jpeg'.format(config['outname']['dph']))

   



# os.chdir('/home/czti/user_area/prakriti/CZTI-fast-transients/blind_interface')

# import ghostscript

# def pdf2jpeg(pdf_input_path, jpeg_output_path):
#     fichier=os.path.basename(pdf_input_path)
#     args = [fichier, # actual value doesn't matter
#             "-dNOPAUSE",
#             "-sDEVICE=jpeg",
#             "-r144",
#             "-sOutputFile=" + jpeg_output_path,
# #             pdf_input_path]
    

#     GS = ghostscript.Ghostscript(*args)

#     return jpeg_output_path












app.add_url_rule('/','/home',home)
if __name__ == '__main__':
    
    WSGIRequestHandler.protocol_version = "HTTP/1.1"
    
    app.run(debug=True, host="0.0.0.0",port=5000)
