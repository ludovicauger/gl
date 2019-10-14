#!/usr/bin/env python

# some python code to generate BUFR tables needed to use
# the L2B Product BUFR template
#
# this code was tested and works correct with the pybufr_ecmwf
# bufr handling module, revision [311]:46612f8a6c73, dated 19-Mar-2014
# see: http://code.google.com/p/pybufr-ecmwf/

# import pybufr_ecmwf
from pybufr_ecmwf.bufr_table import Descriptor
from pybufr_ecmwf.bufr_table import CompositeDescriptor
from pybufr_ecmwf.bufr_table import BufrTable
import numpy, sys, time

# ideas:
# ==>add C-table for FLAG TABLE definitions
# ==>add a more intuitive way to add values using the template object
#    like this:
#
# template.add_descriptor(D_301192,alias='header')
# template.add_delayed_replic_descriptors(max_nr_of_winds,D_301193,
#                                         alias='wind')
# template.add_delayed_replic_descriptors(max_nr_of_profiles,D_301194,
#                                         alias='profile')
#       template.header.sat_id = 48
#       template.header.instr_id = 130
#       etc.
#
#       template.wind.count = 175
#       template.wind[1].wind_id = 1
#       template.wind[1].channel = Channel_Mie [=0]
#       template.wind[1].bin = 1 
#       etc.
#
#       template.profile.count = 8
#       template.profile[1].channel = Channel_Mie [=0]
#       template.profile[1].binclass = Class_Clear [=0]
#       template.profile[1].num_winds = 12
#       template.profile[1].wind_id[1] = 1
#          upto
#       template.profile[1].wind_id[12] = 23
#       etc.

# see: WMO_BUFR_Guide_Layer3-English-only.pdf
#
# p.25 (L3-23)
# for F=0 (table B entries) and F=3 (table D entries)
# classes x=48 to 63 are reserved for local use
# entries y=192-255 within all classes are reserved for local use
#

# varname, reference, name, unit, unit_scale, unit_reference, data_width
# do not use local ECMWF codes anymore, only the proposed WMO codes
B_entries = [
    ('sat_id', '001007', 'SATELLITE IDENTIFIER', 'CODE TABLE 001007', 0, 0, 10),
    ('instr_id', '002019', 'SATELLITE INSTRUMENT', 'CODE TABLE 002019', 0, 0, 11),
    ('orig_center', '001033', 'IDENTIFICATION OF ORIGINATING/GENERATING CENTRE', 'CODE TABLE 001033', 0, 0, 8),
    ('orig_subcenter', '001034', 'IDENTIFICATION OF ORIGINATING/GENERATING SUB-CENTRE', 'CODE TABLE 001034', 0, 0, 8),
    ('year', '004001', 'YEAR', 'YEAR', 0, 0, 12),
    ('month', '004002', 'MONTH', 'MONTH', 0, 0, 4),
    ('day', '004003', 'DAY', 'DAY', 0, 0, 6),
    ('hour', '004004', 'HOUR', 'HOUR', 0, 0, 5),
    ('minute', '004005', 'MINUTE', 'MINUTE', 0, 0, 6),
    ('seconds', '004007', 'SECONDS WITHIN A MINUTE (MICROSECOND ACCURACY)', 'SECOND', 6, 0, 26),
    ('profile_id', '005068', 'PROFILE ID NUMBER', 'NUMERIC', 0, 0, 16), # profile_id
    # WMO:         '005068'
    # LOCAL:       '005234'
    ('wind_id', '005070', 'OBSERVATION IDENTIFIER', 'NUMERIC', 0, 0, 30), # wind_id
    # WMO:      '005070'
    # LOCAL:    '005236'
    ('channel', '005069', 'ADM RECEIVER CHANNEL', "CODE TABLE 005069", 0, 0, 2), # Mie=0 or Rayleigh=1
    # WMO:      '005069'                          "CODE TABLE 005069"
    # LOCAL:    '005237'                          "CODE TABLE 005237"
    ('binclass', '040036', 'LIDAR L2B CLASSIFICATION TYPE', 'CODE TABLE 040036', 0, 0, 4), # Clear=0 or Cloud=1 or ...
    # WMO:       '040036'                                   'CODE TABLE 040036'
    # LOCAL:     '040214'                                   'CODE TABLE 040214'
    ('coord_label', '008091', 'COORDINATES SIGNIFICANCE', 'CODE TABLE 008091', 0, 0, 8), # see table 008091 below
    # WMO:          '008091'                              'CODE TABLE 008091'
    # LOCAL:        '008201'                              'CODE TABLE 008201'
    ('lat', '005001', 'LATITUDE (HIGH ACCURACY)', 'DEGREE', 5, -9000000, 25),
    ('lon', '006001', 'LONGITUDE (HIGH ACCURACY)', 'DEGREE', 5, -18000000, 26),
    ('dt', '004016', 'TIME INCREMENT', 'SECOND', 0, -4096, 13),
    ('alt', '007071', 'HEIGHT (HIGH RESOLUTION)', 'M', 3, -10000000, 26),
    # WMO:  '007071'
    # LOCAL '007200'
    ('azi', '005021', 'BEARING OR AZIMUTH', 'DEGREE TRUE', 2, 0, 16),
    ('elev', '007021', 'ELEVATION (SEE NOTE 2)', 'DEGREE', 2, -9000, 15),
    ('satrange', '040035', 'SATELLITE RANGE', 'M', 0, 380000, 18),
    # WMO:       '040035'
    # LOCAL:     '040215'
    ('int_length', '040029', 'HORIZONTAL OBSERVATION INTEGRATION LENGTH', 'M', 0, 0, 26),
    # WMO:         '040029'
    # LOCAL:       '040216'
    ('HLOS_vel', '040030', 'HORIZONTAL LINE OF SIGHT WIND', 'M/S', 2, -32767, 16),
    # WMO:       '040030'
    # LOCAL:     '040217'
    ('HLOS_vel_error', '040031', 'ERROR ESTIMATE OF HORIZONTAL LINE OF SIGHT WIND', 'M/S', 2, 0, 15),
    # WMO:             '040031'
    # LOCAL:           '040218'
    ('validity', '025187', 'CONFIDENCE FLAG', 'CODE TABLE 025187', 0, 0, 4), # valid=0, invalid=1
    # WMO:       '025187'                     'CODE TABLE 025187'
    # LOCAL:     '025192'                     'CODE TABLE 025192'
    ('P', '010004', 'PRESSURE', 'PA', -1, 0, 14),
    ('T', '012001', 'TEMPERATURE', 'K', 1, 0, 12),
    ('rho', '040037', 'BACKSCATTER RATIO', 'UNITLESS', 3, 500, 20),
    # WMO:  '040037'
    # LOCAL:'040219'
    ('dhlos_dP', '040032', 'DERIVATIVE WIND TO PRESSURE', 'M/S/PA', 3, -100000, 18),
    # WMO:       '040032'
    # LOCAL:     '040220'
    ('dhlos_dT', '040033', 'DERIVATIVE WIND TO TEMPERATURE', 'M/S/K', 3, -100000, 18),
    # WMO:       '040033'
    # LOCAL:     '040221'
    ('dhlos_drho', '040034', 'DERIVATIVE WIND TO BACKSCATTER RATIO', 'M/S', 3, -200000, 19),
    # WMO:         '040034'
    # LOCAL:       '040222'
    ]

# Table 008091 # WMO: 008091 LOCAL: 008201
# 0       Satellite coordinates
# 1       Observations coordinates
# 2       Start of observation
# 3       End of observation
# 4       Horizontal Centre of gravity of observation
# 5       Vertical centre of gravity of the observation
# 6       Top of the observation
# 7       Bottom of the observation
# 8-254   Reserved
# 255     Missing value

# sort on reference code (not needed after all) 
#B_entries = sorted(B_entries,cmp=lambda a,b: a[1]>b[1])

bufr_table_set = BufrTable()

# import global namespace __main__ as g
import __main__ as g
for (varname, reference, name, unit, unit_scale,
     unit_reference, data_width) in B_entries:
    reference_nr = int(reference,10)
    setattr(g, varname, Descriptor(reference_nr, name, unit, unit_scale,
                                   unit_reference, data_width))
    Bdescr = getattr(g, varname)
    bufr_table_set.add_to_B_table(Bdescr)

# test print
#gl = globals()
#for v in gl.keys():
#    print gl[v]

# reference, descriptor_list, comment
# note: codes 348001 and above don't work as expected. No idea why.
D_entries = [
    #'340013 # WMO
    #'340192 # LOCAL
    ('340013',[sat_id,                # satellite id number: 48 for ADM Aeolus
               instr_id,              # instrument id number: 130 for ALADIN
               orig_center,           # originating center: 97 for ESA
               orig_subcenter,        # orig. subcenter: 98 for ECMWF
               year, month, day,      # reference date (observation start)
               hour, minute, seconds, # reference time (observation start)
               profile_id,            # profile id number
               wind_id,               # wind id number 
               channel,               # channel: Mie=0 or Rayleigh=1
               binclass,              # Observation_Type: Clear=0 or Cloud=1 or ...
               #
               coord_label,   # Start of observation =>2
               lat,           # Latitude Start
               lon,           # Longitude Start
               dt,            # Timedelta_Start
               #
               coord_label,   # End of observation =>3
               lat,           # Latitude Stop
               lon,           # Longitude Stop
               dt,            # Timedelta_Stop
               #
               coord_label,   # Centre of gravity of observation => 4
               lat,           # Latitude CoG
               lon,           # Longitude CoG
               dt,            # Timedelta_CoG
               #
               coord_label,   # Top of the observation => 6
               alt,           # Altitude Top
               azi,           # LOS_Azimuth
               elev,          # LOS_Elevation_of_Height_bin to top
               satrange,      # Satellite_Range_of_Height_Bin to top
               #
               coord_label,   # Bottom of the observation => 7
               alt,           # Altitude Bottom
               azi,           # LOS_Azimuth
               elev,          # LOS_Elevation_of_Height_bin to bottom
               satrange,      # Satellite_Range_of_Height_Bin to bottom
               #
               coord_label,   # Vertical centre of gravity of the observation => 5
               alt,           # Altitude VCoG
               azi,           # LOS_Azimuth
               elev,          # LOS_Elevation_of_Height_bin to vcog
               satrange,      # Satellite_Range_of_Height_Bin to vcog
               #
               int_length,     # Integration_Length
               HLOS_vel,       # HLOS Wind_Velocity
               HLOS_vel_error, # Hlos_Error_Estimate
               validity,       # Validity_Flag: valid=0, invalid=1
               P,              # Reference_Pressure
               T,              # Reference_Temperature
               rho,            # Reference_Backscatter_Ratio
               dhlos_dP,       # Rayleigh_Wind_to_Pressure
               dhlos_dT,       # Rayleigh_Wind_to_Temperature
               dhlos_drho],    # Rayleigh_Wind_to_Backscatter_ratio
     "wind result information"),
    # for debugging only:
    # ('301012',[hour,minute],'time info'),
    ]

for (reference, descriptor_list, comment) in D_entries:
    varname = 'D_'+reference
    setattr(g, varname, CompositeDescriptor(reference, descriptor_list,
                                            comment, bufr_table_set))
    Ddescr = getattr(g, varname)
    bufr_table_set.add_to_D_table(Ddescr)

print '='*50
print "B-table:"
print '='*50
bufr_table_set.print_B_table()
print '='*50
print "D-table:"
print '='*50
bufr_table_set.print_D_table()
print '='*50

# define the table name without preceding 'B' or 'D' character
# (which will be prepended by the below write method)
table_name = '_L2B_BUFR_table.txt'
bufr_table_set.write_tables(table_name)

# now use these definitions to create a BUFR template
#
# Granularity: each retrieved wind result will be described
#              by one subset

from pybufr_ecmwf.bufr_template import BufrTemplate

max_nr_of_winds = 3 # 175 # 3 # 175
max_nr_of_profiles = 2 # 8 # 2 # 8
num_subsets = max_nr_of_winds

template = BufrTemplate()
template.add_descriptor(D_340013) # 51 items
# WMO:                  D_340013
# LOCAL:                D_340192

# and use this BUFR template to create a test BUFR message
#
# see this script for an example:
#   example_programs/use_custom_tables_for_encoding.py

from pybufr_ecmwf.bufr_interface_ecmwf import BUFRInterfaceECMWF
bufr = BUFRInterfaceECMWF(verbose=True)

# fill sections 0, 1, 2 and 3

# See BUFR Table A and Common Code Table C-13 for these codes.
bufr_obstype = 23 # Lidar (satellite)
bufr_subtype =  0 # Lidar based missions (for wind, and ...)

msg_datetime = time.localtime()
bufr.fill_sections_0123(bufr_code_centre =  98, # ECMWF
                        bufr_obstype     =  bufr_obstype,
                        bufr_subtype     =  bufr_subtype,
                        bufr_table_local_version  =  2,
                        bufr_table_master         =  0,
                        bufr_table_master_version = 26,
                        bufr_code_subcentre = 0, # L2B processing facility
                        num_subsets = num_subsets,
                        bufr_compression_flag = 192,
                        datetime=msg_datetime)
                        # 64=compression/0=no compression
                        # 128=observed data
                        # 192=compressed observed data
                        
# determine information from sections 0123 to construct the BUFR table
# names expected by the ECMWF BUFR library and create symlinks to the
# default tables if needed
bufr.setup_tables(table_b_to_use='B'+table_name,
                  table_d_to_use='D'+table_name)

# expected nr of descriptors is:
# 11 + max_nr_of_winds*33 + max_nr_of_profiles*27 = 11+1+3*33+1+2*27 = 166
bufr.register_and_expand_descriptors(template)
# retrieve the length of the expanded descriptor list
exp_descr_list_length = bufr.ktdexl
print "exp_descr_list_length = ", exp_descr_list_length

# fill the values array with some dummy varying data
print 'num_subsets = ', num_subsets
print 'bufr.max_nr_expanded_descriptors = ', bufr.max_nr_expanded_descriptors

num_values = num_subsets*bufr.max_nr_expanded_descriptors
values = numpy.zeros(num_values, dtype=numpy.float64) # this is the default

# note: these two must be identical for now, otherwise the
# python to fortran interface breaks down. This also ofcourse is the
# cause of the huge memory use of cvals in case num_values is large.
num_cvalues = num_values
cvals  = numpy.zeros((num_cvalues, 80), dtype=numpy.character)
cvals_index = 0

for subset in range(num_subsets): # one subset for each wind
    
    # note that python starts counting with 0, unlike fortran,
    # so there is no need to take (subset-1)

    i = subset*exp_descr_list_length
    
    # fill the message with some dummy data

    # fill sat_id, instr_id, orig_center, orig_subcenter, year, month, day,
    # hour, minute, seconds, profile_id, wind_id, channel, binclass,
    for v in [48, 130, 97, 98, 2014, 3, 19, 14, 19, 5, 1, 1, 0, 1]: # fill the template
        values[i] = v
        i = i+1
    
    # fill 3 times: coord_label, lat, lon, dt
    for v in [2, 5.1, 55.1, 1.5]*3:
        values[i] = v
        i = i+1

    # fill 3 times: coord_label, alt, azi, elev, satrange, # Top of the observation => 5
    for v in [5, 12000., 45., 53., 400.5e3]*3:
        values[i] = v
        i = i+1

    # fill: int_length, HLOS_vel, HLOS_vel_error, validity,
    for v in [12.e2, -27., 2.5, 0.]:
        values[i] = v
        i = i+1
    
    # fill: P, T, rho, dhlos_dP, dhlos_dT, dhlos_drho
    for v in [100500, 293.5, 1.05, 22., 33., 12.]:
        values[i] = v
        i = i+1

# do the encoding to binary format
bufr.encode_data(values, cvals)

from pybufr_ecmwf.raw_bufr_file import RawBUFRFile
# get an instance of the RawBUFRFile class
bf1 = RawBUFRFile()

output_bufr_file = 'dummy_l2b_bufr_file.bfr'
# open the file for writing
bf1.open(output_bufr_file, 'wb')
# write the encoded BUFR message
bf1.write_raw_bufr_msg(bufr.encoded_message)
# close the file
bf1.close()

##############################
# reopen the BUFR file as test
##############################

print '*'*50
from pybufr_ecmwf.bufr import BUFRReader

input_bufr_file = output_bufr_file
bob = BUFRReader(input_bufr_file, warn_about_bufr_size=False)
bob.setup_tables(table_b_to_use='B'+table_name,
                 table_d_to_use='D'+table_name)

bob.get_next_msg()
print 'num_subsets = ', bob.get_num_subsets()
print 'num_elements = ', bob.get_num_elements()
#print bob.get_names()
#print bob.get_units()
#print bob.bufr_obj.py_unexp_descr_list
#bob.bufr_obj.decode_sections_0123()
#bob.bufr_obj.fill_descriptor_list()

data = bob.get_values_as_2d_array()
print data.shape
# print data

bob.close()

