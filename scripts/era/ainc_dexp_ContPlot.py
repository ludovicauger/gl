from MetPy import *
from MagPy import *
from string import *
from PlotUtil import *
import datetime

# use export METPY_MAGICS_DEBUG=1  to see the Magics.set() instructions

colors = ['blue','red','black']; ncolors=len(colors)

def get_abs(ztab,f):
      z0=f(ztab)
      while type(z0) is list:
        z0=f(z0)
      return z0

def get_minmax(ztab):
      if ztab<>[]:
        ymin=get_abs(ztab,min)
        ymax=get_abs(ztab,max)
      else:
        ymin=-huge; ymax=huge
      if ymin>ymax or ymin==ymax:
        ymin=-huge; ymax=huge
      return [ymin,ymax]

def get_curve(xvalues,yvalues,ldate,lreset_color=True):
      global icolor
      if lreset_color:
         icolor=0
      else:
         icolor+=1
      color=colors[icolor % ncolors]
      if ldate:
         return [Curve(
            graph_line_colour         = color,
            graph_line_thickness      = 8,
            graph_symbol              = "off",
            graph_symbol_marker_index = 1,
            graph_symbol_height       = 0.3,
            legend                    = "off",
            graph_curve_date_x_values = [Date(date1).magicsFormat() for date1 in xvalues],
            graph_curve_y_values      = yvalues,
            ),color]
      else:
         return [Curve(
            graph_line_colour         = color,
            graph_line_thickness      = 8,
            graph_symbol              = "off",
            graph_symbol_marker_index = 1,
            graph_symbol_height       = 0.3,
            legend                    = "off",
            graph_curve_x_values      = xvalues,
            graph_curve_y_values      = yvalues,
            ),color]

def get_curves(xvalues,yvalues,ldate):
      graphts=list(); cols=[]
      if yvalues != [] and type(yvalues[0]) is not list:
        [curve1,color1]=get_curve(xvalues,yvalues,ldate,lreset_color=True)
        graphts.append(curve1); cols.append(color1)
      else:
        for ivalue1 in range(len(yvalues)):
          if yvalues[ivalue1] != []:
            [curve1,color1]=get_curve(xvalues[ivalue1],yvalues[ivalue1],ldate,lreset_color=(ivalue1==0))
            graphts.append(curve1); cols.append(color1)
      return [graphts,cols]

def get_x_axis(xmin,xmax,xtitle,ldate,lgrid):
    axis_optargs={}
    if lgrid:
        axis_optargs['axis_grid']           = "on",
        axis_optargs['axis_grid_colour']    = "grey",
        axis_optargs['axis_grid_thickness'] = 1,
        axis_optargs['axis_grid_line_style']= "dot",
    else:
        axis_optargs['axis_grid']           = "off",
    axis_optargs['axis_title']='on'
    axis_optargs['axis_title_text']=xtitle
    if ldate:
      firstdatetime = datetime.datetime.strptime(str(xmin),'%Y%m%d%H')
      lastdatetime  = datetime.datetime.strptime(str(xmax),'%Y%m%d%H')
      ndays = (lastdatetime - firstdatetime).days
      if ndays<2:
        axis_years_label_height=0.2
        axis_months_label_height=0.2
        axis_days_label_height=0.2
        axis_hours_label_height=0.2
        axis_date_type='hours'
        axis_years_label='on'
        axis_months_label='on'
        axis_days_label='number'
        axis_hours_label='on'
      elif ndays<100:
        axis_years_label_height=0.25
        axis_months_label_height=0.25
        axis_days_label_height=0.25
        axis_hours_label_height=0.01
        axis_date_type='days'
        axis_years_label='on'
        axis_months_label='on'
        axis_days_label='number'
        axis_hours_label='off'
      elif ndays<365:
        axis_years_label_height=0.25
        axis_months_label_height=0.25
        axis_days_label_height=0.01
        axis_hours_label_height=0.01
        axis_date_type='months'
        axis_years_label='on'
        axis_months_label='on'
        axis_days_label='off'
        axis_hours_label='off'
      else:
        axis_years_label_height=0.25
        axis_months_label_height=0.01
        axis_days_label_height=0.01
        axis_hours_label_height=0.01
        axis_date_type='years'
        axis_years_label='on'
        axis_months_label='off'
        axis_days_label='off'
        axis_hours_label='off'
      x_axis = Axis(
        axis_orientation    = "horizontal",
        axis_type           = "date",
        axis_date_min_value = Date(xmin).magicsFormat(),
        axis_date_max_value = Date(xmax).magicsFormat(),
        #axis_title          = "off",
        #axis_date_type                 = 'days',   # YEARS/MONTHS/DAYS/HOURS
        #axis_months_label_composition  = 'three',  # ONE/THREE/FULL
        #axis_days_label                = 'number', # DAY/NUMBER/BOTH/OFF
        axis_date_type                 = axis_date_type,   # YEARS/MONTHS/DAYS/HOURS
        axis_months_label_composition  = 'three',  # ONE/THREE/FULL
        axis_years_label               = axis_years_label,
        axis_months_label              = axis_months_label,
        axis_days_label                = axis_days_label, # DAY/NUMBER/BOTH/OFF
        axis_hours_label               = axis_hours_label,
        axis_years_label_height        = axis_years_label_height,
        axis_months_label_height       = axis_months_label_height,
        axis_days_label_height         = axis_days_label_height,
        axis_hours_label_height        = axis_hours_label_height,
        **axis_optargs
      )
    else:
      x_axis = Axis(
        axis_orientation    = "horizontal",
        axis_type           = "regular",
        axis_min_value      = xmin,
        axis_max_value      = xmax,
        #axis_title          = "off",
        **axis_optargs
      )
    return x_axis

def get_y_axis(yvalues,yaxistype,yaxislabel=''):
      #if yaxistype == 'ml':
        #y_axis = Axis(
          #axis_orientation       = "vertical",
          #axis_type              = "regular",
          #axis_min_value         = yvalues[-1],
          #axis_max_value         = yvalues[ 0],
          #axis_tick_label_first  = "on",
          #axis_tick_label_last   = "on",
          #axis_tick_label_height = 0.3,
        #)
      axis_optargs={
        'axis_orientation':'vertical',
        'axis_type':'regular',
        'axis_title':'on',
        'axis_tick_label_first':'on',
        'axis_tick_label_last':'on',
        'axis_tick_label_height':0.3,
        }
      if yaxistype == "ml":
        level_tick_labels = [str(lev) for lev in yvalues]
        y_axis = Axis(
          axis_min_value         = len(yvalues),
          axis_max_value         = 1,
          axis_tick_label_type   = "label_list",
          axis_tick_label_frequency= 5,
          axis_tick_interval     = 1,
          axis_tick_label_list   = level_tick_labels,
          axis_title_text        = 'Model level',
          **axis_optargs
        )
      elif yaxistype == "pl":
        #level_tick_labels = ["%d hPa" % lev for lev in yvalues[::-1]]              
        level_tick_labels = [str(lev) for lev in yvalues[::-1]]              
        y_axis = Axis(
          axis_min_value         = 1,
          axis_max_value         = len(yvalues),
          axis_tick_label_type   = "label_list",
          axis_tick_interval     = 1,
          axis_tick_label_list   = level_tick_labels,
          axis_title_text        = 'Pressure (hPa)',
          **axis_optargs
        )
      elif yaxistype in ["Latitude","Longitude"]:
        [ymin,ymax]=get_minmax(yvalues)
        y_axis = Axis(
          axis_grid              = "on",
          axis_grid_colour       = "grey",
          axis_grid_thickness    = 1,
          axis_grid_line_style   = "dot",
          axis_min_value         = ymin,
          axis_max_value         = ymax,
          axis_title_text        = yaxistype,
          **axis_optargs
        )
      elif yaxistype == "regular":
        [ymin,ymax]=get_minmax(yvalues)
        y_axis = Axis(
          axis_grid              = "on",
          axis_grid_colour       = "grey",
          axis_grid_thickness    = 1,
          axis_grid_line_style   = "dot",
          axis_min_value         = ymin,
          axis_max_value         = ymax,
          axis_title_text        = yaxislabel,
          **axis_optargs
        )
      else:
        print "ERROR!!!!!!!!! unknown yaxistype",yaxistype
      return y_axis

def get_legend(unit):
      plot_legend = LegendBox(
         legend                        = "on",
         legend_display_type           = "continuous",
         legend_box_x_position         = 1,
         legend_box_y_position         = 1,
         legend_box_x_length           = 100,
         legend_box_y_length           = 100,
         legend_text_colour            = 'black',
         legend_title                  = 'on',
         legend_title_text             = unit,
      )
      return plot_legend

def get_sublay(llegend):
      if llegend:
        sublay = SubLayout(
           layout = AbsoluteLayout([ [3,1,94,10], [92,13,5,75], [6,11,84,69]])
        )
      else:
        sublay = SubLayout(
           layout = AbsoluteLayout([ [3,1,94,10], [6,11,92,69]])
        )
      return sublay

def final_plot(plotf,sublay,plot_title,plot_legend,xaxis,yaxis,graphs):
# DO NOT CHANGE ORDER OF ARGUMENTS. MAGICS IS VERY SENSITIVE.
      args = (xaxis,yaxis)
      if graphs != []:
        for igrapht1 in range(len(graphs)):
          args+=(graphs[igrapht1],)
      if plot_legend is not None:
        plotf(
          sublay(plot_title, plot_legend,
                 DefinitionGroup(*args))
        )
      else:
        plotf(
          sublay(plot_title, 
                 DefinitionGroup(*args))
        )

def update_title_colors(title,cols):
  title2=list()
  ctit=''
  if len(title)==len(cols):
    for ititle1 in range(len(title)):
    #ctit=" <font colour='"+cols[ititle1]+"'>"+title[ititle1]+"</font>"
       ctit+=' '+title[ititle1]+' ('+cols[ititle1]+')'
  else:
    ctit+=title[0]
  title2.append(ctit)
  return title2

# Define ContPlot_tz class

class ContPlot_tz:

   def __init__(self,layout="default",file="ps"):

      if layout=="default":
         self.layout = Layout(
            orientation              = 'landscape',
            format                   = 'a4',
            #layout                   = SimpleLayout(1,3),
            #layout                   = SimpleLayout(1,7,[1,2],[3,4],[5,6]),
            layout                   = AbsoluteLayout([ [1,1,99,4], [1,5,99,32], [1,37,99,32], [1,69,99,31]]),
            subpage_frame_thickness  = 1,
            page_frame               = 'on',
            subpage_frame            = 'on',
            automatic_pages	     = True,
      )
      else:
         self.layout = layout

      self.psfile = Definition(
         ps_file_name = file,
      )
      self.psfile.execute()

   def set_contours(self,values,split="yes",mini=huge,maxi=-huge):

      self.split = string.lower(split)

      contint = 0.0
      contmin = 0.0
      contmax = 0.0

      fmin=min(values)
      fmax=max(values)

      if self.split == "yes":
         if fmin<huge and fmax>-huge:
            extrema = abs(fmax)
            if abs(fmin)>extrema: extrema=abs(fmin)
         if maxi>-huge:
            extrema = maxi

         cposlist = get_cont_list(max=extrema,count=10,first=0)
         contmin  = cposlist[0]
         contmax  = cposlist[len(cposlist)-1]
         contint  = cposlist[1] - contmin
         cneglist = []
         for xp in cposlist:
            cneglist.append(-xp)
         cneglist.reverse()
     
      if self.split == "yes":

         self.shcont_neg = Contour(
            contour                        = "off",
            contour_shade                  = "on",
            contour_level_selection_type   = "level_list",
            contour_level_list             = cneglist,
            contour_shade_max_level        = 0,
            contour_shade_min_level        = -contmax,
            contour_shade_max_level_colour = "rgb(0.9,0.9,1)",
            contour_shade_min_level_colour = "rgb(0,0,1)",
            contour_shade_colour_direction = "clockwise",
            contour_shade_method           = "area_fill",
            contour_highlight              = "off",
            contour_hilo                   = "off",
            contour_label                  = "off",
         )
         
         self.labcont_neg = Contour(
            contour                        = "on",
            contour_shade                  = "off",
            #contour_level_selection_type   = "interval",
            #contour_interval               = 3*contint,
            contour_level_selection_type   = "level_list",
            contour_level_list             = cneglist,
            contour_line_colour            = "grey",
            contour_highlight              = "off",
            contour_hilo                   = "off",
            contour_label                  = "on",
            contour_label_colour           = "black",
            contour_label_blanking         = "off",
            contour_label_frequency        = 3,
         )
         
         self.shcont_pos = Contour(
            contour                        = "off",
            contour_shade                  = "on",
            contour_level_selection_type   = "level_list",
            contour_level_list             = cposlist,
            contour_shade_min_level        = 0,
            contour_shade_max_level        = contmax,
            contour_shade_min_level_colour = "rgb(1,0.9,0.9)",
            contour_shade_max_level_colour = "rgb(1,0,0)",
            contour_shade_colour_direction = "clockwise",
            contour_shade_method           = "area_fill",
            contour_highlight              = "off",
            contour_hilo                   = "off",
            contour_label                  = "off",
         )

         self.labcont_pos = Contour(
            contour                        = "on",
            contour_shade                  = "off",
            #contour_level_selection_type   = "interval",
            #contour_interval               = 3*contint,
            contour_level_selection_type   = "level_list",
            contour_level_list             = cposlist,
            contour_line_colour            = "grey",
            contour_highlight              = "off",
            contour_hilo                   = "off",
            contour_label                  = "on",
            contour_label_colour           = "black",
            contour_label_blanking         = "off",
            contour_label_frequency        = 3,
         )

      else:
      
         if fmin<huge and fmax>-huge:
            #contmin = get_down(fmin)
            #contmax = get_up  (fmax)
            contmin = fmin
            contmax = fmax
         if mini< huge: contmin = mini
         if maxi>-huge: contmax = maxi
         contlist = get_cont_list(min=contmin,max=contmax,count=20)
         #contlist = [195+15*i for i in range(7)]
         contint = contlist[1] - contlist[0]

         #print contmin, contmax, contint, contlist
         self.shcont = Contour(
            contour                        = "off",
            contour_shade                  = "on",
            contour_level_selection_type   = "level_list",
            contour_level_list             = contlist,
            contour_shade_min_level        = contlist[0],
            contour_shade_max_level        = contlist[-1],
            #contour_shade_min_level_colour = "white",
            #contour_shade_max_level_colour = "purple",
            contour_shade_min_level_colour = "cyan",
            contour_shade_max_level_colour = "bluish_purple",
            contour_shade_colour_direction = "clockwise",
            contour_shade_method           = "area_fill",
            contour_highlight              = "off",
            contour_hilo                   = "off",
            contour_label                  = "off",
         )
         
         self.labcont = Contour(
            contour                        = "on",
            contour_shade                  = "off",
            #contour_level_selection_type   = "interval",
            #contour_interval               = 3*contint,
            contour_level_selection_type   = "level_list",
            contour_level_list             = contlist,
            contour_line_colour            = "grey",
            contour_highlight              = "off",
            contour_hilo                   = "off",
            contour_label                  = "on",
            contour_label_colour           = "black",
            contour_label_blanking         = "off",
            contour_label_frequency        = 3,
         )
         
   def plot_2d(self,zvalues,xvalues,yvalues,yaxistype,xtitle,ldate,unit,title=[" "]):
 
      #if zvalues != []:
        #field = Definition(
          ##input_field_organization = 'fitted',
          #input_field = (zvalues,len(xvalues),len(yvalues)),
          #input_field_initial_x_date = Date(xvalues[ 0]).magicsFormat(),
          #input_field_final_x_date   = Date(xvalues[-1]).magicsFormat()
        #)    
 
      #firstdatetime = datetime.datetime.strptime(str(xvalues[ 0]),'%Y%m%d%H')
      #lastdatetime  = datetime.datetime.strptime(str(xvalues[-1]),'%Y%m%d%H')
      #ndays = (lastdatetime - firstdatetime).days
      #if ndays<2:
        #axis_years_label_height=0.2
        #axis_months_label_height=0.2
        #axis_days_label_height=0.2
        #axis_hours_label_height=0.2
        #axis_date_type='hours'
        #axis_years_label='on'
        #axis_months_label='on'
        #axis_days_label='number'
        #axis_hours_label='on'
      #elif ndays<100:
        #axis_years_label_height=0.25
        #axis_months_label_height=0.25
        #axis_days_label_height=0.25
        #axis_hours_label_height=0.01
        #axis_date_type='days'
        #axis_years_label='on'
        #axis_months_label='on'
        #axis_days_label='number'
        #axis_hours_label='off'
      #elif ndays<365:
        #axis_years_label_height=0.25
        #axis_months_label_height=0.25
        #axis_days_label_height=0.01
        #axis_hours_label_height=0.01
        #axis_date_type='months'
        #axis_years_label='on'
        #axis_months_label='on'
        #axis_days_label='off'
        #axis_hours_label='off'
      #else:
        #axis_years_label_height=0.25
        #axis_months_label_height=0.01
        #axis_days_label_height=0.01
        #axis_hours_label_height=0.01
        #axis_date_type='years'
        #axis_years_label='on'
        #axis_months_label='off'
        #axis_days_label='off'
        #axis_hours_label='off'
      #t_axis = Axis(
        #axis_orientation    = "horizontal",
        #axis_type           = "date",
        #axis_date_min_value = Date(xvalues[ 0]).magicsFormat(),
        #axis_date_max_value = Date(xvalues[-1]).magicsFormat(),
        #axis_title          = "off",
        #axis_grid           = "off",
        ##axis_date_type                 = 'days',   # YEARS/MONTHS/DAYS/HOURS
        ##axis_months_label_composition  = 'three',  # ONE/THREE/FULL
        ##axis_days_label                = 'number', # DAY/NUMBER/BOTH/OFF
        #axis_date_type                 = axis_date_type,   # YEARS/MONTHS/DAYS/HOURS
        #axis_months_label_composition  = 'three',  # ONE/THREE/FULL
        #axis_years_label               = axis_years_label,
        #axis_months_label              = axis_months_label,
        #axis_days_label                = axis_days_label, # DAY/NUMBER/BOTH/OFF
        #axis_hours_label               = axis_hours_label,
        #axis_years_label_height        = axis_years_label_height,
        #axis_months_label_height       = axis_months_label_height,
        #axis_days_label_height         = axis_days_label_height,
        #axis_hours_label_height        = axis_hours_label_height,
      #)

      #if yaxistype == "ml":
        #z_axis = Axis(
          #axis_orientation       = "vertical",
          #axis_min_value         = yvalues[-1],
          #axis_max_value         = yvalues[ 0],
          #axis_tick_label_first  = "on",
          #axis_tick_label_last   = "on",
          #axis_tick_label_height = 0.3,
        #)
      #elif yaxistype == "pl":
        #level_tick_labels = ["%d hPa" % lev for lev in yvalues[::-1]]              
        #z_axis = Axis(
          #axis_orientation       = "vertical",
          #axis_min_value         = 1,
          #axis_max_value         = len(yvalues),
          #axis_tick_label_type   = "label_list",
          #axis_tick_interval     = 1,
          #axis_tick_label_list   = level_tick_labels,
          #axis_tick_label_first  = "on",
          #axis_tick_label_last   = "on",
          #axis_tick_label_height = 0.3,
        #)

      #plot_title = MainTitle(
         #text               = title,
         #text_colour        = "black",
         #text_quality       = "medium",
         #text_justification = "left"
      #)

      #plot_legend = LegendBox(
         #legend                        = "on",
         #legend_display_type           = "continuous",
         #legend_box_x_position         = 1,
         #legend_box_y_position         = 1,
         #legend_box_x_length           = 100,
         #legend_box_y_length           = 100,
         #legend_text_colour            = 'black',
      #)
      
      #sublay = SubLayout(
         #layout = AbsoluteLayout([ [5,1,80,10], [92,13,5,75], [10,15,80,70]])
      #)

      [xmin,xmax]=get_minmax(xvalues); optargs_y_axis={}
      
      if yaxistype=='ml':
        ybottom=1
        ytop   =len(yvalues)
      elif yaxistype=='pl':
        ybottom=len(yvalues)
        ytop   =1
      else:
        [ybottom,ytop]=get_minmax(yvalues)
        optargs_y_axis={'yaxislabel':yaxistype}

      if zvalues != []:
        #print "zvalues are ",zvalues
        #print "xvalues are ",xvalues
        #print "yvalues  are ",yvalues
        #print len(zvalues),len(xvalues),len(yvalues)
        if ldate:
           field = Definition(
             #input_field_organization = 'fitted',
             input_field = (zvalues,len(xvalues),len(yvalues)),
             input_field_initial_x_date = Date(xmin).magicsFormat(),
             input_field_final_x_date   = Date(xmax).magicsFormat(),
             input_field_initial_y = ybottom,
             input_field_final_y   = ytop
           )
        else:
           field = Definition(
             #input_field_organization = 'fitted',
             input_field = (zvalues,len(xvalues),len(yvalues)),
             input_field_initial_x = xmin,
             input_field_final_x   = xmax,
             input_field_initial_y = ybottom,
             input_field_final_y   = ytop
           )

      x_axis = get_x_axis(xmin,xmax,xtitle,ldate,False)

      y_axis = get_y_axis(yvalues,yaxistype,**optargs_y_axis)

      plot_title = MainTitle(
         text               = title,
         text_colour        = "black",
         text_quality       = "medium",
         text_justification = "left"
      )

      plot_legend = get_legend(unit)

      sublay = get_sublay(llegend=True)

# DO NOT CHANGE ORDER OF ARGUMENTS. MAGICS IS VERY SENSITIVE.

      if zvalues != [] and self.split == 'yes':
      
          #self.layout.plot(
            #sublay(plot_title, plot_legend,
                   #DefinitionGroup(x_axis,y_axis,field,
                                   #self.shcont_neg,self.shcont_pos,self.labcont_neg,self.labcont_pos))
          #)
          graphts=[field,self.shcont_neg,self.shcont_pos,self.labcont_neg,self.labcont_pos]
      elif zvalues != []:
          #self.layout.plot(
            #sublay(plot_title, plot_legend,
                   #DefinitionGroup(x_axis,y_axis,field,
                                   #self.shcont,self.labcont))
          #)
          graphts=[field,self.shcont,self.labcont]
          
      else:  # produce an empty plot
      
          #self.layout.plot(
            #sublay(plot_title, plot_legend,
                     #DefinitionGroup(x_axis,y_axis))
            #)
          graphts=[]

      #if zvalues != [] and self.split == 'yes':
        #graphts=[self.shcont_neg,self.shcont_pos,self.labcont_neg,self.labcont_pos]
      #elif zvalues != []:
        #graphts=[self.shcont,self.labcont]
      #else:
        #graphts=[]
      final_plot(self.layout.plot,sublay,plot_title,plot_legend,x_axis,y_axis,graphts)
      
      
   def plot_1d(self,yvalues,xvalues,xtitle,ldate,unit,title=[" "]):
 
#      import pdb; pdb.set_trace()
#      to use: metpyd -m pdb (etc...)

      [xmin,xmax]=get_minmax(xvalues)
      #print "x-plotting", xvalues
      #print "y-plotting", yvalues
      x_axis = get_x_axis(xmin,xmax,xtitle,ldate,True)
      
      y_axis = get_y_axis(yvalues,'regular',yaxislabel=unit)
      
      [graphts,cols]=get_curves(xvalues,yvalues,ldate)

      plot_title = MainTitle(
         text               = update_title_colors(title,cols),
         text_quality       = "medium",
         text_justification = "left"
      )

      sublay = get_sublay(llegend=False)

      final_plot(self.layout.plot,sublay,plot_title,None,x_axis,y_axis,graphts)
      
      
   def plot_pagetitle(self,title):

      x_axis = Axis(
        axis_orientation    = "horizontal",
        axis_type           = "regular",
      )
      y_axis = Axis(
        axis_orientation    = "vertical",
        axis_type           = "regular",
      )
      plot_title = MainTitle(
         text               = [title],
         text_colour        = "black",
         text_quality       = "medium",
         text_justification = "left"
      )
      sublay = sublay = SubLayout(
           layout = AbsoluteLayout([ [1,1,98,98], [98,98,1,1]])
        )
      graphts=[]
      final_plot(self.layout.plot,sublay,plot_title,None,x_axis,y_axis,graphts)
   