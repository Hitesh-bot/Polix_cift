from flask import Flask, render_template, request, redirect, url_for
import sqlite3, os
import numpy as np
import pandas as pd
from astropy.table import Table
import subprocess
# from tornado.platform.asyncio import AnyThreadEventLoopPolicy
# import asyncio
# from flask_socketio import SocketIO
import sys
from astropy.time import Time, TimeDelta
import glob
from flask import send_file,send_from_directory
import os
from yaml import load, Loader
# app = Flask(__name__)
# app.config['SECRET_KEY'] = 'secret!'
# socketio = SocketIO(app)
# app.config['SERVER_NAME'] = None

def check_data(nature,outname,ra,dec,byf,rfreq,fwhm,rflux):
	if outname=="" or ra=="" or dec=="" or nature=="":
		return("Check values for Outname or RA or Dec")
	if (nature=="FRB" and (rfreq=="" or fwhm=="" or rflux=="" or rfreq==None or fwhm==None or rflux==None)):
		return("FRB needs rfreq, fwhm and rflux!")
	if (nature=="EMGW" and (byf=="" or byf==None)):
		return("GW needs Baystar file!")
	return(1)

def start_ngrok():
    from pyngrok import ngrok

    url = ngrok.connect(5023)
    print(' * Tunnel URL:', url)
	

app = Flask(__name__,instance_path="/home/czti/transient_search/")
app.config['SERVER_NAME'] = None
motherload_path = '/home/czti/transient_search/'


@app.route('/')
@app.route('/home', methods=['POST','GET'])
def home():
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
			return redirect(url_for('search',cmnd1='python',cmnd2=path2,outname=outname,ra=ra,dec=dec,ttime=str(time.fits)[:-4],nature=nature,byf=byf,rfreq=rfreq,fwhm=fwhm,rflux=rflux))
	return(render_template('homepage.html'))



@app.route('/scan',methods=['POST','GET'])
def scan():
	mdb = sqlite3.connect(f'{motherload_path}/motherload')
	cur = mdb.cursor()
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
	path=filename+'/Angles.txt'
	try:
		return(send_from_directory(os.path.join(app.instance_path,''),path))
	except:
		return(path)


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

@app.route('/search?cmnd1=<cmnd1>&cmnd2=<cmnd2>&outname=<outname>&ra=<ra>&dec=<dec>&ttime=<ttime>&nature=<nature>&byf=<byf>&rfreq=<rfreq>&fwhm=<fwhm>&rflux=<rflux>',methods=['POST','GET'])
def search(cmnd1,cmnd2,outname,ra,dec,ttime,nature,byf,rfreq,fwhm,rflux):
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
		cur.execute("CREATE TABLE IF NOT EXISTS triggers(trigger_id INTEGER)")
		sql="""INSERT OR IGNORE INTO triggers(trigger_id) VALUES (?)"""
		cur.execute(sql,[new_line[0]])
		mdb.commit()
		num=subprocess.Popen(args=line)
		return('CHECK LATER ON SCANNING PAGE!')
	return(render_template('search.html',cmnd=line))

@app.route('/bulkinput?number=<number>',methods=['POST','GET'])
def bulkinput(number):
	if request.method=='POST':
		if request.form['action']=='Submit':
			outnames=request.form.getlist('outname')
			ras=request.form.getlist('ra')
			decs=request.form.getlist('dec')
			times=request.form.getlist('ttime')
			natures=request.form.getlist('nature')
			byfs=request.form.getlist('bayestar_file')
			rfreqs=request.form.getlist('rfreq')
			fwhms=request.form.getlist('fwhm')
			rfluxs=request.form.getlist('rflux')
			# flimits = request.form.getlist('flimits')
			#print(outnames)
			# print(ras)
			# print(decs)
			# print(times)
			# print(byfs)
			checks=[]
			new_lines=[]
			erno=0
			li=''
			for i in range(len(outnames)):
				line=[]
				try:
					ttime=Time(times[i],format='fits')
				except:
					line.append("In entry "+str(1+i)+" Enter time in proper format")

				check=check_data(natures[i],outnames[i],ras[i],decs[i],byfs[i],rfreqs[i],fwhms[i],rfluxs[i])
				if check!=1:
					erno+=1
					line.append(check)
				if line==[]:
					line=['python','/home/czti/fluxlimits_codes/analysis_transient.py',outnames[i],ras[i],decs[i],str(ttime.fits)[:-4],natures[i]]
					new_line=line[2:]
					li=li+outnames[i]+','
					if byfs[i]!='':
						byf=byfs[i]
						line.append("--baystar_file")
						line.append(byf)
						new_line.append(byf)
					else:
						new_line.append(None)

					if rfreqs[i]!="":
						rfreq=rfreqs[i]
						line.append("--rfreq")
						line.append(rfreq)
						new_line.append(rfreq)
					else:
						new_line.append(None)

					if fwhms[i]!="":
						fwhm=fwhms[i]
						line.append("--fwhm")
						line.append(fwhm)
						new_line.append(fwhm)
					else:
						new_line.append(None)

					if rfluxs[i]!="":
						rflux=rfluxs[i]
						line.append("--rflux")
						line.append(rflux)
						new_line.append(rflux)
					else:
						new_line.append(None)
				checks.append(line)
				new_lines.append(new_line)
			if erno==0:
				bulk_name=[request.form['bulk_name']]
				bulk_name.append(li[:-1])
				print(bulk_name)
				mdb = sqlite3.connect(f'{motherload_path}/motherload')
				cur = mdb.cursor()
				sql="""INSERT OR IGNORE INTO bulk_events(bulk_trigger_id,trigger_events) VALUES (?,?)"""
				cur.execute(sql,bulk_name)
				mdb.commit()
				for i,item in enumerate(checks):
					print(item)
					print(new_lines[i])
					sql="""INSERT OR IGNORE INTO trigger_events(trigger_id,ra,dec,ttime,nature,byf,rfreq,fwhm,rflux) VALUES (?,?,?,?,?,?,?,?,?)"""
					cur.execute(sql,new_lines[i])
					mdb.commit()
					sql="""INSERT OR IGNORE INTO triggers(trigger_id) VALUES (?)"""
					cur.execute(sql,[new_lines[i][0]])
					mdb.commit()
					num=subprocess.call(args=item)
				return("Bulk trigger search is done")
			else:
				return(str(checks))

	return(render_template("bulkinput.html",number=number))

app.add_url_rule('/','/home',home)
if __name__ == '__main__':
	#start_ngrok()

	app.run(debug=True, host="0.0.0.0",port=8000)

