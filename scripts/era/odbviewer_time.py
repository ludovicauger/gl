#     20120912     P. Poli

# Usage:
# > use odb
# > python2.7 odbviewer_time.py <input_file> <xaxistype> <plot_title> <plot_id> <npanels> <panel1_yaxislabel> <panel1_nquantities> <panel1_quantity1> <panel1_mathfn1> <panel1_fromwhere1> <panel1_legend1> <panel1_quantity2> <panel1_mathfn2> <panel1_fromwhere2> <panel1_legend2> ... 
# where
#    input_file  is the ODB-1 directory (e.g. "CCMA") or ODB-2 file (e.g. "myodb2.odb")
#    xaxistype   is one of the following:
#                   'yearmonth' for observation YYYYMM
#                   'datehour' for observation date and hour
#                   'date' for observation date' (without hour)
#                   'hour' for observation hour (without date)
#                   'andate' for analysis date'
#                   'mslt' for mean solar local time
#                   'windowhour' for hours since beginning of window
#    plot_title  is the title that will appear on the plot
#    plot_id     is the file suffix (e.g. "number001")
#    npanels     is the (vertical) number of panels
#	 paneli_yaxislabel  is the label to display on the y-axis of panel number i
#    paneli_nquantities is the number of quantities in panel number i
#    paneli_quantityj is the quantity number j in panel number i: "count(*)" for data count, "avg(fg_depar)" for mean O-B etc..
#    paneli_mathfnj  is the python function to apply to the quantityj, e.g. "abs", "math.sqrt"
#    paneli_fromwherej is the FROM/WHERE or WHERE statement to apply for quantity j in panel number i
#                    e.g.. for ODB-1: "from hdr, body where datum_status=1"
#                          for ODB-2: "where datum_status=1"
#    paneli_legendj is the legend number j in the panel number i (e.g. "data count" or "mean O-B")
# ! REMEMBER TO PUT ALL ARGUMENTS BETWEEN QUOTES !

# Externals:
#  Peter Kuchta  Python interface to ODB
#  Graphics team Python interface to MAGICS++

import numpy, datetime, copy, math

import sys

################### VARIABLE PART

#if (len(sys.argv)>1 and len(sys.argv)<>(8+int(sys.argv[3])*2)) or len(sys.argv)==1:
#	print "some arguments missing... using default..."
#	#input_file='/era/odb/e2/1576/ispd2.2/odb2/1919/ispd2.2_191901.odb2'
#	input_file='onebigtseries.odb2'
#	xaxistype='mslt'
#	nquants=2; quantity=[]; legend=[]
#	quantity.append('avg(obsvalue)')
#	quantity.append('avg(obsvalue-fg_depar)')
#	fromwhere='where obsvalue is not NULL and reportype=16002 and varno=110'
#	plot_title='ISPDv2.2 Manual Land SYNOP Surface pressure observations 1 Jan 1900-31 Dec 1909'
#	plot_legend.append('Mean Obs')
#	plot_legend.append('Mean FG')
#	plot_yaxislabel='Pa'
#	plot_id='numberxxxxxx'
#else:
input_file=sys.argv[1]
xaxistype=sys.argv[2]
plot_title=sys.argv[3]
plot_id=sys.argv[4]
npanels=int(sys.argv[5])
iarg=6
plot_yaxislabel=[]
nquants=[]
quantity=[[] for ipanel in range(npanels)]
mathfn=[[] for ipanel in range(npanels)]
fromwhere=[[] for ipanel in range(npanels)]
plot_legend=[[] for ipanel in range(npanels)]
for ipanel in range(npanels):
	plot_yaxislabel.append(sys.argv[iarg])
	iarg+=1
	nquants.append(int(sys.argv[iarg]))
	iarg+=1
	for iquant in range(nquants[ipanel]):
		quantity[ipanel].append(sys.argv[iarg])
		iarg+=1
		mathfn[ipanel].append(sys.argv[iarg])
		iarg+=1
		fromwhere[ipanel].append(sys.argv[iarg])
		iarg+=1
		plot_legend[ipanel].append(sys.argv[iarg])
		iarg+=1
print 'input_file',input_file
print 'xaxistype',xaxistype
print 'plot_title',plot_title
print 'plot_id',plot_id
print 'npanels',npanels
print 'plot_yaxislabel',plot_yaxislabel
print 'nquants',nquants
print 'quantity',quantity
print 'mathfn',mathfn
print 'fromwhere',fromwhere
print 'plot_legend',plot_legend

################### PROGRAM PART

# this part only works for ODB-2
#sys.path.insert(0, '/usr/local/arch_os/apps/Magics/2.14.8/lib/python2.7/site-packages')
#from magmacro import *
from Magics.macro import *
sys.path.insert(0, '/usr/local/apps/odb_api/0.9.23.1/python2.7/site-packages')
import odb
# DECLARING THE ODB QUERIES
# find out how many queries are required (dictacted by the 'fromwhere')
fromwhere_linear=[]
for ipanel in range(npanels):
	for iquant in range(nquants[ipanel]):
		fromwhere_linear.append(fromwhere[ipanel][iquant])
fromwhere_distincts=list(set(fromwhere_linear))
nqueries=len(fromwhere_distincts); iqueries=[[] for ipanel in range(npanels)]; icurves=[[] for iquery in range(nqueries)]
# assign each apparent curve a query number
for ipanel in range(npanels):
	for iquant in range(nquants[ipanel]):
		iqueries[ipanel].append(fromwhere_linear.index(fromwhere[ipanel][iquant]))
		icurves[fromwhere_distincts.index(fromwhere[ipanel][iquant])].append([copy.copy(ipanel),copy.copy(iquant)])
# run each distinct query
xdata0 =[[] for ipanel in range(npanels)]
for ipanel in range(npanels):
	xdata0[ipanel]=[[] for iquant in range(nquants[ipanel])]
xdates0=[[] for ipanel in range(npanels)]
for ipanel in range(npanels):
    xdates0[ipanel]=[[] for iquant in range(nquants[ipanel])]
ydata  =[[] for ipanel in range(npanels)]
for ipanel in range(npanels):
    ydata[ipanel]=[[] for iquant in range(nquants[ipanel])]
plot_xdata=[[] for ipanel in range(npanels)]
for ipanel in range(npanels):
    plot_xdata[ipanel]=[[] for iquant in range(nquants[ipanel])]
plot_ydata=[[] for ipanel in range(npanels)]
for ipanel in range(npanels):
    plot_ydata[ipanel]=[[] for iquant in range(nquants[ipanel])]
plot_xmin=[[] for ipanel in range(npanels)]
for ipanel in range(npanels):
    plot_xmin[ipanel]=[None for iquant in range(nquants[ipanel])]
plot_xmax=[[] for ipanel in range(npanels)]
for ipanel in range(npanels):
    plot_xmax[ipanel]=[None for iquant in range(nquants[ipanel])]
plot_xmindate=[[] for ipanel in range(npanels)]
for ipanel in range(npanels):
    plot_xmindate[ipanel]=[None for iquant in range(nquants[ipanel])]
plot_xmaxdate=[[] for ipanel in range(npanels)]
for ipanel in range(npanels):
    plot_xmaxdate[ipanel]=[None for iquant in range(nquants[ipanel])]
plot_ymin=[[] for ipanel in range(npanels)]
for ipanel in range(npanels):
    plot_ymin[ipanel]=[None for iquant in range(nquants[ipanel])]
plot_ymax=[[] for ipanel in range(npanels)]
for ipanel in range(npanels):
    plot_ymax[ipanel]=[None for iquant in range(nquants[ipanel])]
for iquery1 in range(nqueries):
	print "running query number",iquery1+1,"/",nqueries
	iquant_loc=0; strquants=[]; mathfns=[]
	for icurve in range(len(icurves[iquery1])):
		[ipanel,iquant]=icurves[iquery1][icurve]
		print ipanel,iquant,iquery1
		strquants.append(quantity[ipanel][iquant]+' as quant'+str(iquant_loc))
		try:
			mathfns.append(eval(mathfn[ipanel][iquant]))
			print "will apply math function",mathfn[ipanel][iquant]
		except:
			mathfns.append(None)
			#print "no function added"
		iquant_loc+=1
	strquant=', '.join(strquants)
	if xaxistype=='mslt':
	    strxdata='int(mod(int(mod(24.+lon/180*12.,24))+hour(time)+minute(time)/60.+second(time)/3600.,24))'
	elif xaxistype in ['date','andate']:
	    strxdata=xaxistype
	elif xaxistype=='hour':
		strxdata='hour(time)'
	elif xaxistype=='windowhour':
		strxdata='mod(hour(time)+14,24)'
	elif xaxistype=='datehour':
	    strxdata='date*100+hour(time)'
	elif xaxistype=='yearmonth':
		strxdata='int(date/100)'
	else:
	    print "unknown xaxistype...",xaxistype
	    stop
	odbquery= 'select '+strxdata+' as xdata, '+strquant+'  from "'+input_file+'" '+fromwhere_distincts[iquery1]
	def count(cursor):
	    counter = 0
	    for r in cursor:
	        counter += 1
	    return counter 
	try:
	   c=odb.sql(odbquery)
	   print count(c)
	   c0=count(c)
	except:
	   c0=0
	if c0>0:
		xdata0_loc=[]; xdates0_loc=[]
		nquants_loc=copy.copy(iquant_loc)
		ydata_loc=[[] for iquant_loc in range(nquants_loc)]
		for r in c:
			if xaxistype=='mslt':
				sdate='20040601'
				try:
					rtime=r['xdata']*10000
				except:
					rtime=0.
			elif xaxistype in ['date','andate']:
				sdate=str(r['xdata'])
				rtime=0.
			elif xaxistype in ['hour','windowhour']:
				sdate='20040601'
				try:
					rtime=r['xdata']*10000
				except:
					rtime=0.
			elif xaxistype=='datehour':
				sdate=str(r['xdata'])[0:8]
				rtime=int(str(r['xdata'])[8:10])*10000
			elif xaxistype=='yearmonth':
				sdate=str(r['xdata'])[0:6]+'15' # assign monthly values to the 15 of each month
				rtime=0.
			stime='%6.6i' % rtime
			xdata0_loc.append(sdate[:4]+'-'+sdate[4:6]+'-'+sdate[6:8]+' '+stime[:2]+':'+stime[2:4]+':'+stime[4:6])
			for iquant_loc in range(nquants_loc):
				y00=r['quant'+str(iquant_loc)]
				if mathfns[iquant_loc] is not None:
					try:
						print "running function",iquant_loc,y00
						ydata_loc[iquant_loc].append(mathfns[iquant_loc](y00))
					except:
						try:
							print "actually, trying with abs"
							ydata_loc[iquant_loc].append(mathfns[iquant_loc](abs(y00)))
						except:
							print "well.. giving up"
							ydata_loc[iquant_loc].append(0.)
				else:
					ydata_loc[iquant_loc].append(copy.copy(y00))
			xdates0_loc.append(datetime.datetime(year=int(sdate[:4]),month=int(sdate[4:6]),day=int(sdate[6:8]),hour=int(stime[0:2]),minute=int(stime[2:4]),second=int(stime[4:6])))
		# split the data between the various panels and quants
		iquant_loc=0
		for icurve in range(len(icurves[iquery1])):
			[ipanel,iquant]=icurves[iquery1][icurve]
			xdata0 [ipanel][iquant]=copy.deepcopy(xdata0_loc)
			xdates0[ipanel][iquant]=copy.deepcopy(xdates0_loc)
			ydata  [ipanel][iquant]=copy.deepcopy(ydata_loc[iquant_loc])
			# sort values.. necessary until odb sql supports sorted by...
			mixtosort = zip(xdata0[ipanel][iquant], ydata  [ipanel][iquant]); mixtosort.sort(); xdata_p1, ydata_p= zip(*mixtosort)
			mixtosort = zip(xdata0[ipanel][iquant], xdates0[ipanel][iquant]); mixtosort.sort(); xdata_p2, xdates2= zip(*mixtosort)
			if xdata_p1<>xdata_p2:
				# sanity check
				print "error..."
				stop
			plot_xdata[ipanel][iquant]=list(xdata_p1)
			plot_ydata[ipanel][iquant]=numpy.array(ydata_p,dtype='float64')
			xdates3=list(xdates2)
			plot_xmindate[ipanel][iquant]=xdates3[0]
			plot_xmaxdate[ipanel][iquant]=xdates3[-1]
			plot_xmin[ipanel][iquant]=xdata_p1[0]
			plot_xmax[ipanel][iquant]=xdata_p1[-1]
			plot_ymin[ipanel][iquant]=min(plot_ydata[ipanel][iquant])
			plot_ymax[ipanel][iquant]=max(plot_ydata[ipanel][iquant])
			iquant_loc+=1
# done splitting, now looking for xmin/xmax for whole page
xmins_pop=[]; xmaxs_pop=[]; xmindates_pop=[]; xmaxdates_pop=[];
for ipanel in range(npanels):
	xmins_pop+=plot_xmin[ipanel]
	xmaxs_pop+=plot_xmax[ipanel]
	xmindates_pop+=plot_xmindate[ipanel]
	xmaxdates_pop+=plot_xmaxdate[ipanel]
for tab in [xmins_pop,xmaxs_pop,xmindates_pop,xmaxdates_pop]:
	while None in tab:
		tab.remove(None)
# no data found, terminate here
if xmins_pop==[]:
	print "no data found..."
	exit(0)
xmin=min(xmins_pop)
xmax=max(xmaxs_pop)
xmindate=min(xmindates_pop)
xmaxdate=max(xmaxdates_pop)
ndays=(xmaxdate-xmindate).days

# SETTING X-AXIS OPTIONS FOR DATE
if ndays<2:
	axis_years_label_height=0.1
	axis_months_label_height=0.1
	axis_days_label_height=0.1
	axis_hours_label_height=0.5
	axis_date_type='hours'
	axis_years_label='off'
	axis_months_label='off'
	axis_days_label='number'
	axis_hours_label='on'
elif ndays<60:
	axis_years_label_height=0.5
	axis_months_label_height=0.5
	axis_days_label_height=0.5
	axis_hours_label_height=0.1
	axis_date_type='days'
	axis_years_label='on'
	axis_months_label='on'
	axis_days_label='number'
	axis_hours_label='off'
elif ndays<365:
	axis_years_label_height=0.5
	axis_months_label_height=0.5
	axis_days_label_height=0.1
	axis_hours_label_height=0.1
	axis_date_type='months'
	axis_years_label='on'
	axis_months_label='on'
	axis_days_label='off'
	axis_hours_label='off'
else:
	axis_years_label_height=0.5
	axis_months_label_height=0.1
	axis_days_label_height=0.1
	axis_hours_label_height=0.1
	axis_date_type='years'
	axis_years_label='on'
	axis_months_label='off'
	axis_days_label='off'
	axis_hours_label='off'
axis_tick_label_height=0.5

# DECLARING THE PLOT OUTPUT FILE NAME
myoutput = output({ \
'output_formats': ['ps'], \
'output_name':'ps'+plot_id, \
});
args=()
args+=(copy.deepcopy(myoutput),)

# LOOPING OVER PLOTS
ymarginbel=1.0; ymarginabo=2.5
yheight=42.; ytitleheight=1.5
ylen=(yheight-ytitleheight)/float(npanels); ypos=yheight-ytitleheight-ylen

for ipanel in range(npanels):
	
	# DECLARING THE NEW PLOT
	mypage=page({ \
	'super_page_x_length'      :  29.7, \
	'super_page_y_length'      :  42.0, \
	'layout':'positional', \
    'subpage_x_position': 3.0, \
    'subpage_x_length': 25.0, \
    'subpage_y_position': ypos+ymarginbel, \
    'subpage_y_length': ylen-ymarginabo-ymarginbel, \
    })
	ypos-=ylen
	
	# DECLARING THE GRAPH
	mygraph_s=[]
	colors=['red'  , 'blue' , 'orange', 'cyan'  , 'green' , 'violet', 'brown' , 'black' ]; ncolors=len(colors)
	lines= ['solid', 'dash' , 'dot'   , 'dot'   , 'solid' , 'dash'  , 'dot'   , 'solid' ]
	symbs= [5      , 5      , 5       , 5       , 6       , 6       , 6       , 6       ]
	
	# LOOPING OVER CURVES
	ilegend_entry=-1
	mymins=[]; mymaxs=[]
	for iquant in range(nquants[ipanel]):
		if plot_xdata[ipanel][iquant]<>[]:
			graph_struct={}
			mylegendentry=copy.copy(plot_legend[ipanel][iquant])
			if mylegendentry<> '':
				ilegend_entry+=1
			icurve_pref=ilegend_entry % ncolors
			mycolor=colors[icurve_pref]
			myline =lines [icurve_pref]
			mysymb =symbs [icurve_pref]
			if mylegendentry<> '':
				graph_struct['graph_symbol']='on'
				graph_struct['graph_symbol_marker_index']=mysymb
				graph_struct['graph_symbol_colour']=mycolor
				graph_struct['graph_symbol_height']=0.3
				graph_struct['legend']='on'
				graph_struct['legend_user_text']="<font colour='"+mycolor+"'> "+mylegendentry+"</font>"
				graph_struct['graph_line_thickness']=8
			else:
				graph_struct['graph_symbol']='off'
				graph_struct['legend']='off'
				graph_struct['graph_line_thickness']=1
			graph_struct['graph_line_colour']=mycolor
			graph_struct['graph_line_style']=myline
			graph_struct['graph_curve_date_x_values']=plot_xdata[ipanel][iquant]
			graph_struct['graph_curve_y_values']=plot_ydata[ipanel][iquant]
			mygraph_s.append(mgraph( graph_struct ))
			mymins.append(plot_ymin[ipanel][iquant])
			mymaxs.append(plot_ymax[ipanel][iquant])
	
	# DECLARING OTHER ELEMENTS AND MAKING THE PLOT
	if mygraph_s<>[]:
		
		# DECLARING THE GRAPH PROJECTION
		myprojection = mmap({ \
			'subpage_map_projection' : 'cartesian', \
			});
		
		# DECLARING THE X-AXIS
		myxaxis = maxis({ \
			'axis_orientation' : 'horizontal', \
			'axis_type' : 'date', \
			'axis_grid' : 'on', \
			'axis_grid_colour' : 'grey', \
			'axis_grid_thickness' : 1, \
			'axis_grid_line_style' : 'dot', \
			'axis_date_min_value' : xmin, \
			'axis_date_max_value' : xmax, \
			'axis_date_type' : axis_date_type, \
			'axis_years_label' : axis_years_label, \
			'axis_months_label' : axis_months_label, \
			'axis_days_label' : axis_days_label, \
			'axis_hours_label' : axis_hours_label, \
			'axis_years_label_height' : axis_years_label_height, \
			'axis_days_label_height' : axis_days_label_height, \
			'axis_hours_label_height' : axis_hours_label_height, \
			'axis_months_label_height' : axis_months_label_height, \
			'axis_tick_label_height' : axis_tick_label_height, \
			});
		
		# DECLARING THE Y-AXIS
		ymin0=min(mymins); ymax0=max(mymaxs)
		myyaxis = maxis({ \
		'axis_orientation' : 'vertical', \
		'axis_type' : 'regular', \
		'axis_grid' : 'on', \
		'axis_grid_colour' : 'grey', \
		'axis_grid_thickness' : 1, \
		'axis_grid_line_style' : 'dot', \
		'axis_min_value' : ymin0, \
		'axis_max_value' : ymax0, \
		'axis_tick_label_height' : 0.5, \
		'axis_title_text': plot_yaxislabel[ipanel], \
		});
		
		# DECLARING THE TITLE
		lines =[plot_title]
		mytitle = mtext({ \
		"text_lines" : lines, \
		"text_html" : "true", \
		"text_colour" : "black", \
		"text_font_size" : 0.6, \
		"text_mode": "positional", \
		"text_box_x_position": 1.5, \
		"text_box_y_position": yheight-ytitleheight, \
		"text_box_x_length": 20., \
		"text_box_y_length": ytitleheight, \
		"text_border": "off", \
		"text_justification" : "left", \
		})
		
		# DECLARING THE LEGEND
		mylegend = mlegend({ \
		"legend": "on", \
		"legend_text_colour":"black", \
		'legend_text_font_size': 0.5, \
		})
		
		# BEWARE BELOW: THE ORDER MATTERS
		args+=(copy.deepcopy(mypage),)
		args+=(copy.deepcopy(myprojection),)
		args+=(copy.deepcopy(myxaxis),)
		args+=(copy.deepcopy(myyaxis),)
		for mygraph_s1 in mygraph_s:
			args+=(copy.deepcopy(mygraph_s1),)
		args+=(copy.deepcopy(mytitle),)
		args+=(copy.deepcopy(mylegend),)

# CALLING MAGICS
plot(*args)
# done

