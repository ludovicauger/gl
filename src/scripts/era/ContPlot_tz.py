from MetPy import *
from MagPy import *
from string import *
from PlotUtil import *

# Define ContPlot_tz class

class ContPlot_tz:

   def __init__(self,layout="default",file="ps"):

      if layout=="default":
         self.layout = Layout(
            orientation              = 'landscape',
            format                   = 'a4',
            layout                   = SimpleLayout(1,2),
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

         self.cont = Contour(
            contour                        = "on",
            contour_shade                  = "off",
            contour_level_selection_type   = "interval",
            contour_interval               = 3*contint,
            contour_line_plotting          = "split",
            contour_split_line_plot        = "off",
            contour_highlight              = "off",
            contour_hilo                   = "off",
            contour_label                  = "on",
         )
         
      else:
      
         if fmin<huge and fmax>-huge:
            contmin = get_down(fmin)
            contmax = get_up  (fmax)
         if mini< huge: contmin = mini
         if maxi>-huge: contmax = maxi
         contlist = get_cont_list(min=contmin,max=contmax,count=20)
         contint = contlist[1] - contlist[0]

         self.shcont = Contour(
            contour                        = "off",
            contour_shade                  = "on",
            contour_level_selection_type   = "level_list",
            contour_level_list             = contlist,
            contour_shade_min_level        = contmin,
            contour_shade_max_level        = contmax,
            contour_shade_min_level_colour = "white",
            contour_shade_max_level_colour = "purple",
            contour_shade_colour_direction = "anticlockwise",
            contour_shade_method           = "area_fill",
            contour_highlight              = "off",
            contour_hilo                   = "off",
            contour_label                  = "off",
         )
         
         self.cont = Contour(
            contour                        = "on",
            contour_shade                  = "off",
            contour_level_selection_type   = "interval",
            contour_interval               = 3*contint,
            contour_line_colour            = "grey",
            contour_highlight              = "off",
            contour_hilo                   = "off",
            contour_label                  = "on",
         )
         

   def plot(self,values,dates,levels,levtype,title=[" "]):
 
      if values != []:
        field = Definition(
          input_field_organization = 'fitted',
          input_field = (values,len(dates),len(levels))
        )    
  
      t_axis = Axis(
        axis_orientation    = "horizontal",
        axis_type           = "date",
        axis_date_min_value = Date(dates[ 0]).magicsFormat(),
        axis_date_max_value = Date(dates[-1]).magicsFormat(),
        axis_title          = "off",
        axis_grid           = "off",
        axis_date_type                 = 'days',   # YEARS/MONTHS/DAYS/HOURS
        axis_months_label_composition  = 'three',  # ONE/THREE/FULL
        axis_days_label                = 'number', # DAY/NUMBER/BOTH/OFF
      )

      if levtype == "ml":
        z_axis = Axis(
          axis_orientation       = "vertical",
          axis_min_value         = levels[-1],
          axis_max_value         = levels[ 0],
          axis_tick_label_first  = "on",
          axis_tick_label_last   = "on",
          axis_tick_label_height = 0.3,
        )
      elif levtype == "pl":
        level_tick_labels = ["%d hPa" % lev for lev in levels[::-1]]              
        z_axis = Axis(
          axis_orientation       = "vertical",
          axis_min_value         = 1,
          axis_max_value         = len(levels),
          axis_tick_label_type   = "label_list",
          axis_tick_interval     = 1,
          axis_tick_label_list   = level_tick_labels,
          axis_tick_label_first  = "on",
          axis_tick_label_last   = "on",
          axis_tick_label_height = 0.3,
        )

      plot_title = MainTitle(
         text               = title,
         text_colour        = "black",
         text_quality       = "medium",
         text_justification = "left"
      )

      plot_legend = LegendBox(
         legend                        = "on",
         legend_display_type           = "continuous",
         legend_box_x_position         = 1,
         legend_box_y_position         = 1,
         legend_box_x_length           = 100,
         legend_box_y_length           = 100,
         legend_text_colour            = 'black',
         legend_automatic_text_extrema = "NONE",
      )
      
      sublay = SubLayout(
         layout = AbsoluteLayout([ [5,1,80,10], [92,13,5,75], [10,15,80,70]])
      )

# DO NOT CHANGE ORDER OF ARGUMENTS. MAGICS IS VERY SENSITIVE.

      if values != []:
      
        if self.split == "yes":
          self.layout.plot(
            sublay(plot_title, plot_legend,
                   DefinitionGroup(t_axis,z_axis,field,
                                   self.shcont_neg,self.shcont_pos,self.cont))
          )
        else:
          self.layout.plot(
            sublay(plot_title, plot_legend,
                   DefinitionGroup(t_axis,z_axis,field,
                                   self.shcont,self.cont))
          )
          
      else:  # produce an empty plot
      
        self.layout.plot(
          sublay(plot_title, plot_legend,
                   DefinitionGroup(t_axis,z_axis))
          )
      
      
      
      
