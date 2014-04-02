# Plotting program for observation feedback, on a 1 degree x 1 degree lat x lon map

#     20120131     P. Poli

# usage:
# > use odb
# > python2.7 odbviewer_map.py <input_file> <quantity> <fromwhere> <plot_title> <plot_legend> <plot_id>
# where
#    input_file  is the ODB-1 directory (e.g. "CCMA") or ODB-2 file (e.g. "myodb2.odb")
#    quantity    is the quantity to plot: "count(*)" for data count, "avg(fg_depar)" for mean O-B etc..
#    fromwhere   is, e.g.. for ODB-1: "from hdr, body where datum_status=1"
#                          for ODB-2: "where datum_status=1"
#    plot_title  is the title that will appear on the plot
#    plot_legend is the name of the quantity displayed in the legend (e.g. "data count" or "mean O-B")
#    plot_id     is the file suffix (e.g. "number001")
# ! REMEMBER TO PUT ALL ARGUMENTS BETWEEN QUOTES !

import sys
sys.path.insert(0, '/usr/local/apps/Magics/2.18.1/lib/python2.7/site-packages')
#from magmacro import *
from Magics.macro import *

################### VARIABLE PART

if len(sys.argv)<>7:
	print "some arguments missing... using default..."
	#input_file='/era/odb/e2/1576/ispd2.2/odb2/1919/ispd2.2_191901.odb2'
	#input_file='onebigtseries.odb2'
	#quantity='avg(obsvalue)'
	#fromwhere='where obsvalue is not NULL and reportype=16002 and varno=110 and ppcode=0'
	#plot_title='ISPDv2.2 Manual Land SYNOP Surface pressure observations 1 Jan 1900-31 Dec 1909'
	#plot_legend='Mean observation at sea-level (Pa)'
	#plot_id='numberxxxxxx'
	#input_file='/era/odb/ei/osdb_temp/1473/hare/ODBCMP2012020100/ODBCMP.conv'
	input_file='/era/odb/ei/osdb_temp/1510/hare/ODBCMP.conv1978120100/ODBCMP.conv'
	quantity='count(*)'
	fromwhere="from hdr, body where varno=110 and obsvalue is not null and ppcode=0 and ((obstype=1 and codetype in (21,23,24)) or obstype=4)"
	plot_title='Ps observations at station level from ship or buoy'
	plot_legend='Obscount'
	plot_id='numberxxxxxx'
else:
	input_file=sys.argv[1]
	quantity=sys.argv[2]
	fromwhere=sys.argv[3]
	plot_title=sys.argv[4]
	plot_legend=sys.argv[5]
	plot_id=sys.argv[6]

grid=5.0 # grid resolution, in degrees
################### PROGRAM PART

#marker size is 0.55 for a grid of 5.0 degrees
grid0=5.0 ; sz0=0.55  # do not touch this part

# DECLARING THE PLOT OUTPUT FILE NAME
myoutput = output({ \
'output_formats': ['ps'], \
'output_name':'ps'+plot_id, \
});

# DECLARING THE COASTLINES PLOTTING OPTIONS
mycoastlines = pcoast({ \
'map_coastline_land_shade' : 'off', \
'map_coastline_land_shade_colour' : 'white', \
'map_coastline_sea_shade' : 'off', \
'map_coastline_sea_shade_colour' : 'white', \
})

# DECLARING THE ODB QUERY
sg=str(grid)
sg2=str(grid/2.0)
mydata = odb_filter({ \
'path':input_file, \
### for ODB-1
#'query': 'select int(degrees(lat)) as lat, int(degrees(lon)) as lon, '+quantity+' as quant '+fromwhere, 
### for ODB-2
'query': 'select (floor((lat+'+sg2+')/'+sg+')*'+sg+') as lat, (floor((lon+'+sg2+')/'+sg+')*'+sg+') as lon, '+quantity+' as quant '+fromwhere, 
})

# DECLARING WHAT IS TO BE PLOTTED
myodb = odb_geopoints({ \
'odb_data': mydata, \
'odb_latitude_variable' :'lat', \
'odb_longitude_variable' : 'lon', \
'odb_value_variable': 'quant', \
})

# DECLARING AN AUTOMATIC COLOR SCALE
sz=sz0/grid0*grid
mysymbol = psymb({ \
'legend' : 'on', \
'symbol_table_mode' : 'advanced', \
'symbol_advanced_table_max_level_colour': 'red', \
'symbol_advanced_table_marker_list': [18], \
'symbol_advanced_table_min_level_colour': 'blue', \
'symbol_advanced_table_colour_direction': 'clockwise', \
'symbol_advanced_table_height_list' : [sz], \
'symbol_type':'marker', \
})

# DECLARING A LEGEND
mylegend = plegend({ \
'legend' : 'on', \
'legend_text_colour':'black', \
'legend_display_type':'continuous', \
})

# DECLARING A TITLE (WHICH RETAINS AUTOMATIC STUFF RETURNED ON THE FIRST 2 LINES OF THE TITLE)
mytext = ptext({ \
'text_justification': 'left', \
'text_line_count':4, \
'text_line_3':plot_title, \
'text_line_4':'Coloring: '+plot_legend, \
'text_colour':'navy', \
})

## RUN A QUERY AND OPEN AN EXTERNAL EDITOR TO SHOW THE RESULTS BEFORE PLOTTING
## => this first runs the ODB query and then invokes a text editor to pop-up a window
#examine(mydata)

# RUN THE WHOLE THING
# => this first runs the ODB query and then invokes MAGICS++
plot(myoutput, mycoastlines, myodb, mysymbol, mylegend, mytext)
