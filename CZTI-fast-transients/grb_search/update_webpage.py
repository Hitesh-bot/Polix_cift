import webbrowser
import subprocess
import astrosat_time as conv
import argparse
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import matplotlib.gridspec as gridspec
import pandas as pd
import os, glob

def make_webpage(dirname,tablename,veto,master):
	if(veto):
		newarr = """("sort",'','s','s','f','f','f','f','','f','f','f','f','f','f','f','f','f');"""
		page = open('htmlfiles/'+dirname+'/'+tablename,'w')
		initsort = '4'
	elif(master):
		newarr = """("sort",'f','s','f','f','f','f','f','f');"""
		page = open('htmlfiles/'+tablename,'w')
		initsort = '1'
	else:
		newarr = """("sort",'','s','s','f','f','f','f','','','','f','f','f','f','f','f','f',
					'f','f','f','f','f','f','f','f','f','f','f','f','f','f','f','f','f','f','f','f','f','f');"""
		page = open('htmlfiles/'+dirname+'/'+tablename,'w')
		initsort = '4'

	msg = """ <html>
	<h1> GRBs detetcted by automated pipeline in CZTI data </h1>
	<body>
	<style>
	table, th, td {
	    border: 1px solid black;
	}
	th, td {
	    padding: 15px;
	}
	</style>

	<script type="text/javascript" src="../gs_sortable.js"></script>
	<script type="text/javascript">
	<!--
	var TSort_Data = new Array """ + newarr + """
	var TSort_Icons = new Array ('V', ' &#923;');
	var TSort_Initial = """ + initsort + """;
	tsRegister();
	// -->
	</script> 

	"""

	page.write(msg)
	return page

def tbl_to_html(dirname):
	tbls = glob.glob('csvfiles/'+dirname+'/*')
	for tbl in tbls:
		tablename = os.path.basename(tbl)[0:-4]+'.html'
		data = pd.read_csv(tbl)
		pd.set_option('display.max_colwidth', -1)
		htmltbl = data.to_html(table_id="sort",escape=False)
		if('veto' in tablename):
			page = make_webpage(dirname,tablename,True,False)
		else:
			page = make_webpage(dirname,tablename,False,False)
		page.write(htmltbl)
		page.write('</body></html>')
		page.close()

def make_master():
	mastercsv = pd.read_csv('csvfiles/master.csv')
	tablename = 'master.html'
	dirname = ''
	page = make_webpage(dirname,tablename,False,True)
	pd.set_option('display.max_colwidth', -1)
	page.write(mastercsv.to_html(table_id = "sort",escape=False))
	page.write('</body></html>')
	page.close()
