 #! /usr/bin/python 
# A development of the old thinning script in order to do more proper thinning/superobbing
# of the polar volume radar data from opera in hdf5 files.
# 2. Changes the names of the files so they fit the existing script schaffolding
# 3. Script will skip files that has not been quality controlled
# 4. If thinning wanted instead of SuperObbing, Set thinning = 1 below!
# First version  on 2013-10-31 by mda@dmi.dk simple thinning on raw files 
# Second version on 2014-10-20 by mda@dmi.dk simple thinning on qc files
# Third version  on 2014-10-28 by mda@dmi.dk and martin.ridal@smhi.se SuperObbing and smarter thinning
# SuperObbing
# usage: arg1 = Date exemple 201511140200
# Thinning
# usage: arg1 = New resolution (m) exemple 2000.0
#        arg2 = Date exemple 201511140200
# ToDo: 
# Spain needs to be included as well as a few central european countries!
# fix the lack of wmoid for the island radars!
# Insert Max elevation angle!
import os
import sys,getopt,string
import numpy as np
from array import *
import h5py
import glob
import time
import random
from multiprocessing import Process, Queue, current_process, freeze_support


# General Settings:
filematch ='*.h5'
thinning=0
# Some parameters that are needed as input
newrscale     = 6000     #Bin size in metres
newrayscale   = 3        #Azimuth angle in degrees
restorethresh = 108      #Level of quality to accept
clearsky_dbz  = 0        #Below this level, in dBz, is clear sky
arclim        = 6000     #Maximum size in ray direction


#Individual Country Settings Change if Approppriate
dkname=["dkbor","dkrom","dksin","dkste","dkvir"]
dkid = ["06194","06096","06034","06173","06103"]
sename=["seang","searl","sease","sehud","sekir","sekkr","selek","selul","seosu","seovi","sevar","sevil"]
seid=["02606","02451","02588","02334","02032","02666","02430","02092","02200","02262","02600","02570"]
dename=["demem","deoft","deemd","deham","deros","dehan","debln","deess","defld","deumd","deneu","dedrs","denhb","detur","deeis","defbg","demuc","desna","depro","dehnr","deboo"]
deid=["10950","10629","10204","10147","10169","10338","10384","10410","10440","10356","10557","10488","10605","10832","10780","10908","10871","10873","10392","10339","10132"]
nlid=["06260","06234"]
nlname=["nldbl","nldhl"]
bename=["bejab","bewid"]
beid=["06410","06477"]
noname=["nobml","norst","noand","nohas","nosta","nohur","nohgb","norsa","nober","nosmn"]
noid=["01405","01104","01018","01042","01206","01498","01438","01247","01079","01136"]
plid=["12374","12514","12544","12579","12331","12220","12151","12568"]
plname=["plleg","plram","plpas","plrze","plpoz","plswi","plgda","plbrz"]
fiid=["02975","02941","02954","02918","02933","02870","02840","02925","02995","02775"]
finame=["fivan","fiika","fianj","fikuo","fikor","fiuta","filuo","fivim","fikes","fipet"]
eeid=["26038","26232"]
eename=["eehar","eesyr"]
frid=["07145","07005","07510","07255","07436","07129","07182","07658","07629","07167","07461","07223","07569","07745","07381","07671","07108","07774","07637","07083","07336","07274","07606","07291"]
frname=["frtra","frabb","frbor","frbou","frgre","frcae","frnan","frnim","frtou","frtro","frlep","frtre","frbol","fropo","frniz","frcol","frpla","frale","frmcl","frave","frche","frbla","frmom","frmte"]
ieid=["03962","03969"]
iename=["iesha","iedub"]
hrid=["14256","14280"]
hrname=["hrbil","hrosi"]
#------------------------
#
# Function run by worker processes
#

def worker(input):
    for func, args in iter(input.get, 'STOP'):
        calculate(func, args)

#
# Function used to calculate result
#

def calculate(func, args):
    func(*args)
    return '%s says that %s%s ' % \
        (current_process().name, func.__name__, args)

#------------------------
def check_wmoid(fid):
    table = fid['what']
    for item in table.attrs.keys():
        if (item == 'source'):
           source = table.attrs['source']
           if (source[4:6] == 'NL'):
#              print "in the NL list",source[13:18]
               if (source[13:18]=='nldbl'):
                   wmoid="06260"
               elif (source[13:18]=='nldhl'):   
                   wmoid="06234"
           else:
               wmoid = source[4:9]
    if wmoid in dkid:
        how = fid['how']
        antgain = how.attrs['antennagain']
        pulsewidth = how.attrs['pulsewidth']
        wavelength = 100.0 * float(how.attrs['wavelength'])
        sensitivity = -108.0
    if wmoid in seid:
        how1 = fid['/how']
#       wavelength = how1.attrs['wavelength']
        for item in how1.attrs.keys():
            if (item == 'antgain'):
                antgain = how1.attrs['antgain']
            if (item == 'wavelength'):
                 wavelength = how1.attrs['wavelength']
        how = fid['/dataset1/how']
        for item in how.attrs.keys():
            if (item == 'antgain'):
                antgain = how.attrs['antgain']
            if (item == 'wavelength'):
                 wavelength = how.attrs['wavelength']
        how = fid['/dataset1/how']
#        antgain = how.attrs['antgain']
        pulsewidth = how.attrs['pulsewidth']
#        wavelength = how.attrs['wavelength']
        sensitivity = -108.0
    if wmoid in deid:
        antgain = 45.0
        pulsewidth = 0.79
        wavelength = 5.33
        sensitivity = -108.0
    if wmoid in nlid:
        antgain=45.3
        pulsewidth=0.79
        wavelength=5.33
        sensitivity = -108.0
    if wmoid in beid:
        how = fid['how']
        antgain = 45.3
        pulsewidth = 0.79
        wavelength = float(how.attrs['wavelength']) 
#       wavelength = float(how.attrs['wavelength']) * 100.0
        print wavelength
        sensitivity = -108.0
    if wmoid in noid:
        antgain = 45.0
        pulsewidth = 0.5
        wavelength  = 5.35
        sensitivity = -108.0
    if wmoid in plid:
        how = fid['how']
       # This is wrong so get in contact with the polish people and get real numbers!
        antgain=45.0 # Polish Radars lack this number at the moment! 
        pulsewidth = 0.79 # Polish Radars lack this number at the moment! 
        wavelength = how.attrs['wavelength']
        sensitivity = -108.0
    if wmoid in fiid:
        how1 = fid['/how']
#       wavelength = how1.attrs['wavelength']
        for item in how1.attrs.keys():
            if (item == 'antgain'):
                antgain = how1.attrs['antgain']
            if (item == 'wavelength'):
                wavelength = how1.attrs['wavelength']
        how = fid['/dataset1/how']
        for item in how.attrs.keys():
            if (item == 'antgain'):
                antgain = how.attrs['antgain']
            if (item == 'wavelength'):
                wavelength = how.attrs['wavelength']

        how = fid['/dataset1/how']
        pulsewidth = how.attrs['pulsewidth']
        sensitivity = -108.0
    if wmoid in eeid:
        how = fid['how']
        antgain = how.attrs['antgain']
        wavelength = how.attrs['wavelength']
        how2 = fid['/dataset1/how']
        pulsewidth = how2.attrs['pulsewidth']
        sensitivity = -108.0
    if wmoid in frid:
        antgain=45.3 # French Radar Data lacks these numbers, found them in an article
        pulsewidth=0.79 
        wavelength = 5.33
        sensitivity = -108.0
    if wmoid in ieid:
        how = fid['how']
        antgain = 45.0
        wavelength = how.attrs['wavelength']
        pulsewidth = 0.8
        sensitivity = -108.0
    if wmoid in hrid:
        how = fid['/dataset1/how']
        pulsewidth = how.attrs['pulsewidth']
        how = fid['how']
        antgain = how.attrs['antgain']
        wavelength = how.attrs['wavelength']
        sensitivity = -108.0

    return antgain,pulsewidth,wavelength,sensitivity
    
def copyattr(groupoid,name,groupood):
    global nbinsp,factorp,nrays,nbins
    if (name) not in groupood:
       group=groupood.create_group(name)

    for item in groupoid.attrs.keys():
        if (item == 'rscale'):
#          group.attrs[item] = newrscale
           group.attrs.create(item,newrscale,dtype=np.float64)
#          print "attribute type = ",group.attrs[item].dtype
        elif (item == 'nbins'):
           factor = groupoid.attrs['rscale']/newrscale
           factorp = int(1/factor)
           nbins = groupoid.attrs[item]
           nbinsp = int(nbins*factor)
           group.attrs[item] = nbinsp
        elif (item == 'nrays'):
           nrays = groupoid.attrs[item]
           group.attrs[item] = groupoid.attrs[item]
        else:
           group.attrs[item] = groupoid.attrs[item]

def oldgrid(groupoid,name):
    global nrays,nbins,rscale
    for item in groupoid.attrs.keys():
        if (item == 'rscale'):
           rscale = groupoid.attrs['rscale']
        if (item == 'nbins'):
           nbins = groupoid.attrs[item]
        if (item == 'nrays'):
           nrays = groupoid.attrs[item]

def getgrid(groupoid,name):
    global nbinsp,factorp,nrays,nbins
    for item in groupoid.attrs.keys():
        if (item == 'nbins'):
           factor = groupoid.attrs['rscale']/newrscale
           factorp = int(1/factor)
           nbins = groupoid.attrs[item]
           nbinsp = int(nbins*factor)
        elif (item == 'nrays'):
           nrays = groupoid.attrs[item]

def newgrid(nbins,nrays,rscale,newrscale,newrayscale):
  # Calculates the new thinner grid to be used by all elevations
  binfactor = int(newrscale/rscale)
  newnbins  = int(nbins/binfactor)

  rayscale  = 360./nrays
  if (thinning == 1):
      rayfactor = int(round(1.0/rayscale))
  else:
      rayfactor = int(round(newrayscale/rayscale))

  newnrays  = int(nrays/rayfactor)

  return newnbins,newnrays,binfactor,rayfactor

def scan_nr(fid):
    nscans = 0
    groupid = fid['/']
    for item in groupid.keys():
        if "dataset" in item: nscans = nscans + 1

#   print "Number of datasets =",nscans
    return nscans

def nr_datas(groupid):
    datas = 0
    for item in groupid.keys():
        if "data" in item: datas = datas + 1

    return datas

def controlled(fid):
    table = fid['/dataset1/']
    for item in table.keys():
        if ('quality' in item): 
            qc_check = 1
            return qc_check 
        else:
            qc_check = 0
    return qc_check

def overlapping(fid):
   table = fid['how']
   if ('nscans' in table.attrs.keys()):
      nscans = table.attrs['nscans']
   else:
      nscans = scan_nr(fid)
   
   if ('beamwidth' in table.attrs.keys()):
      beamwidth = table.attrs['beamwidth']
   else:
      beamwidth = 1.0
   
   print"There are ",nscans," scans in file with a beamwidth = ",beamwidth
#  print"with a beamwidth ",beamwidth
   groupid=fid['/']
   lowest=90.0
   scanlist=[]
   anglelist=[]
   for i in range(nscans):
       j=i+1
       grpn = "/dataset%d" % (j) + "/where/"
       wgrpn = fid[grpn]
       elangle = wgrpn.attrs['elangle']
       if (elangle < lowest): 
           lowest=elangle
           lscan=j

   scanlist.append(lscan)
   anglelist.append(lowest)
   print "scan nr:",lscan,"contains the elevation smallest angle = ",lowest
   while (len(scanlist) < nscans):
       lowest=90.0
       nextscan=100
       for i in range(nscans):
           j=i+1
           if (j not in scanlist):
               grpn = "/dataset%d" % (j) + "/where/"
               wgrpn = fid[grpn]
               elangle = wgrpn.attrs['elangle']
               if (elangle < lowest):
                   lowest=elangle
                   nextscan=j    
       scanlist.append(nextscan)
       anglelist.append(lowest)
             
   print "Order of scans : ",scanlist           
   print 'Angles of scans :',["%0.2f" % i for i in anglelist]
   finallist=scanlist
   for i in reversed(range(len(scanlist))):
       if (i>0):
           if (anglelist[i]-anglelist[i-1] < 0.5*beamwidth):
               if (anglelist[i-1] >= beamwidth*0.5):
#                  print i,anglelist[i],anglelist[i-1]
#                  print "removing = ",i,anglelist[i]
                   del finallist[i]
                   del anglelist[i]
               else:
#                  print i
                   break
#  print "part finallist = ",finallist
#  print "part anglelist = ",anglelist
   deadlist=finallist
#  print deadlist
#  print anglelist
   for i in reversed(range(len(deadlist))):
       if (beamwidth*0.5 > anglelist[i]):
#          print i,finallist[i]
           del finallist[i]
   print "Final list after removal scheme "
   print "Order of scans : ",finallist           
   print "Length of final list : ",len(finallist)
   return finallist
           
def createthin(data,quality,gain,offset,nbins,nrays,newnbins,newnrays,binfactor):

# dataso    = zeros((newnrays,newnbins))
# qualityso = zeros((newnrays,newnbins))
  dataso    = np.zeros((newnrays,newnbins)) + 255
  qualityso = np.zeros((newnrays,newnbins)) + 255

  for rray in range (0,nrays):
      newbbins=0
      for bbin in range(0,nbins,binfactor):
          datatmp = data[rray,bbin:bbin+binfactor]
          qualtmp = quality[rray,bbin:bbin+binfactor]
          mindex = np.argmin(qualtmp)
          dataso[rray,newbbins]=data[rray,bbin+mindex]
          qualityso[rray,newbbins]=quality[rray,bbin+mindex]
#         print rray,nrays,bbin,nbins,binfactor, newbbins, newnbins
#         print dataso.shape,qualityso.shape
          if ( (newbbins + binfactor) > newnbins ):
              break
          else:
              newbbins= newbbins + 1

  return dataso,qualityso

# ------------------

def createso(data,quality,gain,offset,nbins,nrays,newnbins,newnrays,binfactor,rayfactor,restorethresh,clearsky,rscale):
  # All observations below xx dBz is regarded as clear sky
  # For radial wind this is set to zero
  clearlim = (clearsky - offset)/gain

 # Create the new matrices initialized with "nodata"
# dataso    = zeros((newnrays1,newnbins1)) + 255
# qualityso = zeros((newnrays1,newnbins1)) + 255
  dataso    = np.zeros((newnrays,newnbins)) + 255
  qualityso = np.zeros((newnrays,newnbins)) + 255

  # Step through the rays in steps of rayfactor
  # and bins in steps of bin factor to craete a small tmp matrix
  raycount = -1

  for rray in range (0,nrays,rayfactor):
      if (rray+rayfactor > nrays):
          break

      raycount = raycount + 1
      bincount = -1
      for bbin in range (0,nbins,binfactor):
          if(bbin+binfactor > nbins):
              break

          bincount = bincount + 1

          radius = bbin * rscale
          arclength = (nrays/360)*rayfactor/360 * np.pi * 2 * radius
          if (arclength/arclim <= 1):
             rayfactor1 = rayfactor
          elif (arclength/arclim <= 2) and (arclength/arclim > 1):
             rayfactor1 = rayfactor-1
          else:      
             rayfactor1 = rayfactor-2
          if (rayfactor1 < 1):
              rayfactor = 1
          
          datatmp = data[rray:rray+rayfactor1,bbin:bbin+binfactor]
          qualtmp = quality[rray:rray+rayfactor1,bbin:bbin+binfactor]

          # Calculate how many obspoints gives i.e. 30% of the superobs
          # To be used with count1
          col,row = np.shape(datatmp)
          noobsinso = col*row
          percentage = int(noobsinso*0.3)          
          
      
          # Create a super obs from this smaller matrix if conditions are fulfilled 
          count1 = 0
          count2 = 0
          count3 = 0
          sotmp  = 0
          for raytmp in range (0,rayfactor1):
              for bintmp in range (0,binfactor):
                  if (datatmp[raytmp,bintmp] > clearlim) and (qualtmp[raytmp,bintmp] < restorethresh): 
                      sotmp  = sotmp + datatmp[raytmp,bintmp]
                      count1 = count1 + 1
                  elif (datatmp[raytmp,bintmp] <= clearlim) and (qualtmp[raytmp,bintmp] < restorethresh): 
                      count2 = count2 + 1
                  else:
                      count3 = count3 + 1

          if (count1>percentage):
              # Rainy pixels of good quality
              dataso[raycount,bincount] = sotmp/count1
              qualityso[raycount,bincount] = 1      # Arbitrary value below restorthresh
          elif(count2>0):
              # Clear pixels of good quality
              dataso[raycount,bincount] = 0
              qualityso[raycount,bincount] = 1    # Arbitrary value below restorthresh
          else:
              # All pixels are of poor quality
              dataso[raycount,bincount] = 254     # Arbitrary value within observation range
              qualityso[raycount,bincount] = 254  # Arbitrary value above restorthresh
           
  return dataso,qualityso

# ------------------

def createso_dow(data,quality,nbins,nrays,newnbins,newnrays,binfactor,rayfactor,rscale):

 # Create the new matrices initialized with "nodata"
# dataso    = zeros((newnrays1,newnbins1)) + 255
# qualityso = zeros((newnrays1,newnbins1)) + 255
  dataso    = np.zeros((newnrays,newnbins)) + 255
  qualityso = np.zeros((newnrays,newnbins)) + 255

  # Step through the rays in steps of rayfactor
  # and bins in steps of bin factor to create a small tmp matrix
  raycount = -1

  for rray in range (0,nrays,rayfactor):
      if (rray+rayfactor > nrays):
          break

      raycount = raycount + 1
      bincount = -1
      for bbin in range (0,nbins,binfactor):
          if(bbin+binfactor > nbins):
              break

          bincount = bincount + 1

          radius = bbin * rscale
          arclength = (nrays/360)*rayfactor/360 * np.pi * 2 * radius
          if (arclength/arclim <= 1):
             rayfactor1 = rayfactor
          elif (arclength/arclim <= 2) and (arclength/arclim > 1):
             rayfactor1 = rayfactor-1
          else:      
             rayfactor1 = rayfactor-2
          if (rayfactor1 < 1):
              rayfactor = 1
          
          datatmp = data[rray:rray+rayfactor1,bbin:bbin+binfactor]
          qualtmp = quality[rray:rray+rayfactor1,bbin:bbin+binfactor]

          # Calculate how many obspoints gives i.e. 30% of the superobs
          # To be used with count1
          col,row = np.shape(datatmp)
          noobsinso = col*row
          percentage = int(noobsinso*0.3)          
          
      
          # Create a super obs from this smaller matrix if conditions are fulfilled 
          count1 = 0
          count3 = 0
          sotmp  = 0
          for raytmp in range (0,rayfactor1):
              for bintmp in range (0,binfactor):
                  if (datatmp[raytmp,bintmp] < 255) and (datatmp[raytmp,bintmp] > 0): 
                      count1 = count1 + 1
                      if (count1 == 1):
                          sotmp = np.array([datatmp[raytmp,bintmp]])
                      else:
                          sotmp = np.append(sotmp,datatmp[raytmp,bintmp])
                  else:
                      count3 = count3 + 1
          if (count1>percentage):
              # Enough information to create a superobs
              # Check that the std is not too large
              tmpmean = np.mean(sotmp)
              stdtmp  = np.std(sotmp)
#              print "STD = ",stdtmp, tmpmean, count1
              if (stdtmp < 10):
                  dataso[raycount,bincount] = tmpmean
                  qualityso[raycount,bincount] = 1      # Arbitrary value below restorthresh, not really used
              else:
                  # Too large std to be used
                  dataso[raycount,bincount] = 255     # No data
                  qualityso[raycount,bincount] = 254  # Arbitrary value above restorthresh, not really used
          else:
              # Too few observations in this subset to be used
              dataso[raycount,bincount] = 255     # No data
              qualityso[raycount,bincount] = 254  # Arbitrary value above restorthresh, not really used
           
  return dataso,qualityso

# ------------------

def convert(filename,dummy):
    fid = h5py.File(filename, mode = "r",libver='earliest')
# Check Variables like gain and offset!
# rename unambiguousvelocity to VI etc in Version
    print "Now working on file = ",filename
    qc_checked = 0
    qc_checked=controlled(fid)
    if (qc_checked == 0):
       print "------------------------------------------"
       print 'WARNING:'
       print 'File not quality controlled, skipping = ',filename  
    else:
        table = fid['how']
        if ('nscans' in table.keys()):
           nscans = table.attrs['nscans']
        else:
           nscans = scan_nr(fid)
        if ( nscans > 1 ):
            finallist=overlapping(fid)
        else:
            finallist=[1]
            print "Only one elevation => No elevation check made!!"
#       print "inside convert we have ",finallist
# Opening a new file for writing with a pre-index of 'r'
        pfilename=proroot+'/'+'r'+filename
        print 'Output file =',pfilename
        with h5py.File(pfilename, mode = "w") as fod: 
        #fod = h5py.File(pfilename, mode = "w",driver='stdio')
# Reading and storing the root layer attributes
# HOW
#       table = fid['how']
#       if ('nscans' in table.keys()):
#          nscans = table.attrs['nscans']
#       else:
#          nscans = scan_nr(fid)

#       print 'Numbers of elevations in ',filename,' =',nscans
         copyattr(table,'how',fod)

# WHERE
         table = fid['where']
         copyattr(table,'where',fod)

# WHAT
         table = fid['what']
         copyattr(table,'what',fod)

# loop through the data sets and break if elevation angle to steep!
         setnr = 0
         count = 0
#       print "number of scans:",len(finallist)
         table = fod['/how']
         table.attrs['nscans']=len(finallist)

#       print len(finallist)
         for i in range(len(finallist)):
           varnr = 0
           setnr = setnr + 1
# new datasetX to outfile
           grpn = "/dataset%d" % (setnr)
           grpo = fod.create_group(grpn)
           grpow = grpn + '/where'
           grpohow = grpn +'/how'
# old datasetX from in file
           grps = "/dataset%d" % (finallist[setnr-1])
#          print "dataset = ",grps
           grpi = fid[grps]
           grpsw = grps + '/where'
           wherei = fid[grpsw]
           oldgrid(wherei,grpow)
           nbinsp,nraysp,binfactor,rayfactor=newgrid(nbins,nrays,rscale,newrscale,newrayscale) 
# here the newgrid parameters should be used!!
           copyattr(wherei,grpow,grpo)
           grpih = grps + '/how'
           grpoh = grpn + '/how'
           grpihh = 'how'
           if grpihh in grpi.keys():
              howi = fid[grpih]
              copyattr(howi,grpoh,grpo) 
              antgain,pulsewidth,wavelength,sensitivity = check_wmoid(fid)
              fod[grpoh].attrs['sensitivity']=sensitivity
              if "antgain" not in grpo.attrs:
                  fod[grpoh].attrs['antgain']=antgain
              if "pulsewidth" not in grpo.attrs:
                  fod[grpoh].attrs['pulsewidth']=pulsewidth
              if "wavelength" not in grpo.attrs:
                  fod[grpoh].attrs['wavelength']=wavelength
           else:
               grouphow = fod.create_group(grpoh)
               antgain,pulsewidth,wavelength,sensitivity = check_wmoid(fid)
               grouphow.attrs['antgain'] = antgain
               grouphow.attrs['pulsewidth']=pulsewidth
               grouphow.attrs['wavelength']=wavelength
               grouphow.attrs['sensitivity']=sensitivity

# put in check of wmoid here and direct to correct fix subroutine!
# datasetX/what
           grpiw = grps + '/what'
           grpow = grpn + '/what'
           whati = fid[grpiw]
           copyattr(whati,grpow,grpo)
           nr_vars = nr_datas(grpi)
           qdata  = np.zeros((int(nrays),int(nbins)))
           pqdata = np.zeros((int(nraysp),int(nbinsp)))
           dsetnq = "/dataset%d/quality1" % (finallist[setnr-1])
#           if dsetnq in fid[dsetnq]:
#               dsetnqh = "/dataset%d/quality3/how" % (finallist[setnr-1])
#               qhow = fid[dsetnqh]
#               if "qi_total" in qhow.attrs['task']:
#                   dsetnq = "/dataset%d/quality3" % (finallist[setnr-1])
#                   print "found qi_total in qualityset 3"
#               else:
#                   dsetnq = "/dataset%d/quality1" % (finallist[setnr-1])
#           else:
#               dsetnq = "/dataset%d/quality1" % (finallist[setnr-1])
#          print "dsetnq = ",dsetnq
#      if dsetnq in fid.keys(): Took this out, wasn't doing its job!
           grpq=fid[dsetnq]
           qdata = grpq['data'].value

           for j in range(nr_vars):
              dsetnm = "/dataset%d/data%d" % ((finallist[setnr-1]), (j+1))
              anm = dsetnm+'/what'
              grp = fid[anm]
              if (grp.attrs['quantity'] == 'DBZH') or (grp.attrs['quantity'] == 'VRAD'):
                 varnr = varnr + 1
                 data   = np.zeros((int(nrays),int(nbins)))
                 pdata  = np.zeros((int(nraysp),int(nbinsp)))
                 newname="/dataset%d" % (setnr)
                 grpo=fod ["/"]
# Reading the attributes from the input file
                 anmo = newname+"/data%d" % (varnr) + '/what'
                 copyattr(grp,anmo,grpo)
                 offset=grp.attrs['offset']
                 gain=grp.attrs['gain']
# ----------------------
                 anw = newname + '/where'
                 fod[anw].attrs['nbins']=nbinsp 
                 fod[anw].attrs['nrays']=nraysp
# And now for the data 
                 grpd=fid[dsetnm]
                 data = grpd['data'].value
             # Reflectivity
                 if (grp.attrs['quantity'] == 'DBZH'):
                     clearsky = clearsky_dbz
                     if (thinning == 1):
                         pdata,pqdata = createthin(data,qdata,gain,offset,nbins,nrays,nbinsp,nraysp,binfactor)
                     else:
                         pdata,pqdata = createso(data,qdata,gain,offset,nbins,nrays,nbinsp,nraysp,binfactor,rayfactor,restorethresh,clearsky,rscale)            
             # Doppler Wind
                 if (grp.attrs['quantity'] == 'VRAD'):
                     clearsky = offset
                     if (thinning == 1):
                         pdata,dummydata = createthin_dow(data,qdata,nbins,nrays,nbinsp,nraysp,binfactor)
                     else:
                         pdata,dummydata = createso_dow(data,qdata,nbins,nrays,nbinsp,nraysp,binfactor,rayfactor,rscale)            

                 dataname="/dataset%d/data%d" % ((setnr), (varnr))+'/data'
                 fod.create_dataset(dataname,data=np.int_(pdata),chunks=(int(nraysp),int(nbinsp)),compression='gzip',compression_opts=6)

           qualityname="/dataset%d/quality1" % ((setnr))+'/data'
           fod.create_dataset(qualityname,data=np.int_(pqdata),chunks=(int(nraysp),int(nbinsp)),compression='gzip',compression_opts=6)

if __name__ == "__main__":
    freeze_support()
    start = time.time()

# Check the input arguments
    newroot = ''
    proroot = ''
    argv = sys.argv[1:]
    try:
        opts, args = getopt.getopt(argv,"hd:i:o:",["date=","indir=","outdir="])
    except getopt.GetoptError:
        print 'prepopera.py -d <yyyymmdhh> -i <inputdir> -o <outputdir>'
        sys.exit(2)
    for opt, arg in opts:
        if opt == '-h':
            print 'prepopera.py -d <yyyymmddhh> -i <inputdir> -o <outputdir>'
            sys.exit()
        elif opt in ("-d", "--date"):
            sdate = arg
        elif opt in ("-i", "--indir"):
            newroot = arg
        elif opt in ("-o", "--outdir"):
            proroot = arg
    print 'Date is       :', sdate
    print 'Input dir is  :', newroot
    print 'Output dir is :', proroot

#    print "Number of arguments:", len(sys.argv), 'arguments.'
#    print "Argument List:", str(sys.argv)
#    datum   = int(sys.argv[1])
#    newroot = str(sys.argv[2])
#    proroot = str(sys.argv[3])

    NUMBER_OF_PROCESSES = 10
#    sdate=sys.argv[1]
    YY=sdate[:4] 
    MM=sdate[4:6]
    DD=sdate[6:8]
    HH=sdate[8:10]
    MI=sdate[10:12]
#    proroot= proroot + '/' + YY + '/' + MM + '/' + DD
    if not os.path.exists(proroot):
        os.makedirs(proroot)

    os.chdir(newroot)
    newrscale_store = newrscale

#    fnames='*_' + str(datum) + '*.h5'
    fnames='*_qcvol_' + YY + MM + DD + "T" + HH + MI + '*Z.h5'
    print fnames
    print newroot
    inumb=1
    length = len(glob.glob(fnames))
    if (length == 0):
        print "No files to process for this date!!"
        exit()
    else:
        TASKS = [(convert, (vfile,0)) for vfile in glob.glob(fnames)]
        print TASKS
    # Create queues
        task_queue = Queue()
    # Submit tasks
        for task in TASKS:
            task_queue.put(task)
    # Start worker processes
        for i in range(NUMBER_OF_PROCESSES):
            Process(target=worker, args=(task_queue,)).start()
        # Tell child processes to stop
        for i in range(NUMBER_OF_PROCESSES):
            task_queue.put('STOP')



 #      for vfile in glob.glob(fnames):
 #          print "------------------------------------------"
 #          print "Processing ",inumb," of ",len(glob.glob(fnames))
 #          print "------------------------------------------"
 #          print vfile
 #          convert(vfile)
 #          inumb = inumb + 1

    end = time.time()
    print "------------------------------------------"
    print "The preprocessing time of ",len(glob.glob(fnames))," took : ",(end-start)
    print "Meaning a total of ",((end-start)/60.0)," min "
#   print "Meaning a total of ",((end-start)/60.0)," min or ",((end-start)/(len(glob.glob(fnames))))," sec/file"
 
