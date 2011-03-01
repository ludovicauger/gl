from math import *

# Define some constants
contour_count_max = 10
huge = 1.0e+20
epsilon = 1.0e-8

# Define some nice looking colours
colours_neg = ["rgb(0,0,0.5)"   ,"rgb(0,0,0.85)" ,"rgb(0.25,0,1)",
               "blue_purple"    ,"greenish_blue" ,"blue_green",
               "bluish_green"   ,"yellow_green"  ,"greenish_yellow"]

colour_zero = ["yellow"]

colours_pos = ["orangish_yellow","orange_yellow" ,"yellowish_orange",
               "orange"         ,"reddish_orange","red_orange",
               "orangish_red"   ,"red"           ,"magenta"]

favorites={}
favorites[1]=[8]
favorites[2]=[4,8]
favorites[3]=[4,8,9]
favorites[4]=[2,6,8,9]
favorites[5]=[2,4,6,8,9]
favorites[6]=[1,3,5,7,8,9]
favorites[7]=[1,2,4,6,7,8,9]
favorites[8]=[1,2,3,5,6,7,8,9]
favorites[9]=[1,2,3,4,5,6,7,8,9]
favorites[10]=[1,2,3,4,5,6,7,8,9,0]

# Useful stuff...

def mmin(x):
   xmin=huge
   for y in x:
      if -huge<y and y<huge:
         if y<xmin: xmin=y
   if xmin==huge:
      raise ValueError, "Cannot find min"
   return xmin

def mmax(x):
   xmax=-huge
   for y in x:
      if -huge<y and y<huge:
         if y>xmax: xmax=y
   if xmax==huge:
      raise ValueError, "Cannot find max"
   return xmax

def get_up(x):
   if x==0.0:
      y=0.0
   elif x<0:
      y=-get_down(abs(x))
   else:
      e=floor(log10(x))
      m=x*pow(10,-e)
      y=ceil(m)+epsilon
      y*=pow(10,e)
   return y

def get_down(x):
   if x==0.0:
      y=0.0
   elif x<0:
      y=-get_up(abs(x))
   else:
      e=floor(log10(x))
      m=x*pow(10,-e)
      y=floor(m)-epsilon
      y*=pow(10,e)
   return y

# Find appropriate interval to get count contours at most.
# Maximum number of contours must verify 1<=count<=100.

def get_cont_list(max,min=0.0,count=contour_count_max,first=1):
   intvlist=[100.0,80.0,50.0,40.0,25.0,20.0,
              10.0, 8.0, 5.0, 4.0, 2.5, 2.0, 1.0]
   shift={}
   shift[2]=[ 20.0,20.0,10.0,10.0, 5.0, 5.0,
               2.0, 2.0, 1.0, 1.0, 0.5, 0.5, 0.2]
   shift[3]=[ 50.0,40.0,20.0,20.0,10.0,10.0,
               5.0, 4.0, 2.0, 2.0, 1.0, 1.0, 0.5]

# first=0: skip first contour
# first=1: first contour at min
# first=2: shift first contour from min
# first=3: shift first contour more from min

   if count<2  : raise ValueError, "count<=1"
   if count>100: raise ValueError, "count>100"
   if min>=max : raise ValueError, "min>=max"
   if first not in [0,1,2,3]: raise ValueError, "unknown first"

   x=max-min
   e=ceil(log10(x))-2
   m=x*pow(10,-e)

   if first==0:
      ncont=count
   else:
      ncont=count-1

   ii=-1
   for dx in intvlist:
      icont=ceil(m/dx)
      if icont<=ncont:
         ii += 1
   dx = intvlist[ii]
   dy = dx * pow(10,e)

   contlist = []

   if first==1:
      yfirst = min
      contlist.append(yfirst)
   if first>1:
      dmin = shift[first][ii]
      ymin = dmin * pow(10,e)
      yfirst = min + ymin
      contlist.append(yfirst)

   y = min
   while y<max:
      y += dy
      contlist.append(y)

   return contlist

# Get nice colours

def get_colours(count,mode="full",yello=False):

   if count<1: raise ValueError, "Error count<1"
   colours = []

   if mode=="pos":
      if yello: count -= 1
      if count>10: raise ValueError, "Error: count too large"
      if yello: colours += colour_zero
      for ii in favorites[count]:
         colours.append(colours_pos[ii-1])

   elif mode=="neg":
      if yello: count -= 1
      if count>10: raise ValueError, "Error: count too large"
      for ii in favorites[count]:
         colours.append(colours_neg[ii-1])
      if yello: colours += colour_zero

   elif mode=="full":
      if count>19: raise ValueError, "Error: count too large"
      nn=count//2
      if yello and count%2==0: nn -= 1
      colours += get_colours(count=nn,mode="neg")
      if yello or count%2==1: colours += colour_zero
      np=count//2
      colours += get_colours(count=np,mode="pos")

   else:
      raise ValueError, "Unknown mode"

   return colours

