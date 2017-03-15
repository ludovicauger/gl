#!/usr/bin/env python

# Extract the geolocations from the GRND_TRACK file and write out in format suitable
# for L1B_pred_orb_to_ODB tool input (*predic_orbit.hdr)
# Created by Mike Rennie:  04/11/2015

import numpy as np
import sys, getopt
import datetime as dt

def main(argv):
    ''' Function to sort out the arguments

    '''
    inputfile = ''
    outputfile = ''
    start_datetime = ''
    end_datetime = ''
    try:
        opts, args = getopt.getopt(argv,"hi:o:s:e:",["help", "ifile=","ofile=", "start=", "end="])
    except getopt.GetoptError:
        usgage()
        sys.exit(2)
    if len(sys.argv[1:]) == 0:
        usage()
        sys.exit(2)
    for opt, arg in opts:
        if opt == '-h':
            print 'convert_gt_hdr.py -i <inputfile> -o <outputfile> -s <start_datetime> -e <end_datetime>'
            sys.exit()
        elif opt in ("-i", "--ifile"):
            inputfile = arg
        elif opt in ("-o", "--ofile"):
            outputfile = arg
        elif opt in ("-s", "--start"):
            start_datetime = arg
        elif opt in ("-e", "--end"):
            end_datetime = arg
    return {'inputfile':inputfile, 'outputfile':outputfile ,'start_datetime':start_datetime, 'end_datetime':end_datetime }


def usage():
    print 'convert_gt_hdr.py -i <inputfile> -o <outputfile> -s <start_datetime> -e <end_datetime>'
    

def read_GT_file(file_name):
    ''' Read the .DBL part of the ground track file (predicted orbit)
       e.g. AE_OPER_GRND_TRACK_20150916T000000_20150923T000000_0001.DBL 

    Epoch (UTC)------------  Nadir lat-----  Nadir lon------  OffPoint lat---  OffPoint lon---
    2015/09/16-00:00:00.000      0.21780953     -90.04027607       0.68788526     -87.55229511
    2015/09/16-00:00:03.000      0.41228469     -90.07657458       0.88214177     -87.58866403


    '''
    data = np.genfromtxt(file_name, usecols=[0,1,2,3,4],skiprows=3, dtype=None)

    return data
   

def write_hdr_file(data,file_name, start_datetime, end_datetime):
    ''' *predic_orbit.hdr file has format:
        number of along-orbit points (i8)
        YYYYMMDD HHMMSS lat lon type

        N.B. the old file had seqno also, but this is not read by the L1B_prd_orb_to_ODB tool

        Only write out data in the time range specified.

    '''

    #Convert reference datetimes into python module format, for comparison
    # expected format: YYYYMMDDHHmmSS
    #                  01234567890123
    # note, end is first item NOT in list
    yyyy= start_datetime[0:4]
    mm = start_datetime[4:6]
    dd = start_datetime[6:8]

    hh= start_datetime[8:10]
    minute = start_datetime[10:12]
    ss = start_datetime[12:14]
 
    # put date time into Python module format 
    # year, month, day, hour, minute, second
    datetime_start=dt.datetime(int(yyyy), int(mm), int(dd),int(hh),int(minute),int(ss))

    print datetime_start

    yyyy= end_datetime[0:4]
    mm = end_datetime[4:6]
    dd = end_datetime[6:8]

    hh= end_datetime[8:10]
    minute = end_datetime[10:12]
    ss = end_datetime[12:14]

    # put date time into Python module format 
    # year, month, day, hour, minute, second
    datetime_end=dt.datetime(int(yyyy), int(mm), int(dd),int(hh),int(minute),int(ss))

    print datetime_end

    
    #loop through the date-time of each row
    n_rows=data.shape[0]
    print 'Number of rows available in the GRND_TRACK file:', n_rows    

    str_list= []   #list for storing the output for writing

    #count number of rows within time range
    count = 0
    for i in range(n_rows):
        row=data[i]
        yyyy= row[0][0:4]
        mm = row[0][5:7]
        dd = row[0][8:10]

        hh= row[0][11:13]
        minute = row[0][14:16]
        ss = row[0][17:19]

        # put date time into Python module format 
        # year, month, day, hour, minute, second
        datetime_val=dt.datetime(int(yyyy), int(mm), int(dd),int(hh),int(minute),int(ss))

        #Check the row's date time is within the range for the AUX_MET generator
        if datetime_start <= datetime_val <= datetime_end:
            count += 1
            #construct the date-time in expected format
            date=yyyy+mm+dd
            time=hh+minute+ss

            #Write nadir
            str_list.append(date+' '+time+' '+str('% 15.8f' %row[1])+' '+str('% 15.8f' %row[2])+' 0\n')

            #Write off-nadir
            str_list.append(date+' '+time+' '+str('% 15.8f' %row[3])+' '+str('% 15.8f' %row[4])+' 1\n')

    print "Date-times within range:", count

    # Only write output file if there are some matching data
    if count > 0:
        # Open output ASCII file
        f = open(file_name, 'w')

        #Write number of off-nadir (or nadir) within the time range
        f.write(str(count)+'\n')

        # Write out the stored information
        for line in str_list:
            f.write(line)

        f.close()
    else:
        print "Unexpected behaviour: no GRND_TRACK data within the time range were found.  Therefore not creating the file: "+file_name
        sys.exit(2)

#1.  Get arguments
if __name__ == "__main__":
   arguments = main(sys.argv[1:])

print "input file:", arguments['inputfile']
print "output file:", arguments['outputfile']
print "start datetime:", arguments['start_datetime']
print "end datetime:", arguments['end_datetime']

#2.  Read the GRND_TRACK file
data=read_GT_file(arguments['inputfile'])

print data.shape
print 'example GRND_TRACK contents:'
print data

#3.  Write the time range selected data into format suitable for L1B_pred_orb_to_ODB tool 
write_hdr_file(data, arguments['outputfile'], arguments['start_datetime'], arguments['end_datetime'])

