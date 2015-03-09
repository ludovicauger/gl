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
from pybufr_ecmwf.bufr_table import Replicator
from pybufr_ecmwf.bufr_table import BufrTable
import numpy, sys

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
B_entries = [
    ('sat_id', '001007', 'SATELLITE IDENTIFIER', 'CODE TABLE 001007', 0, 0, 10),
    ('instr_id', '002019', 'SATELLITE INSTRUMENTS', 'CODE TABLE 002019', 0, 0, 11),
    ('orig_center', '001033', 'IDENTIFICATION OF ORIGINATING/GENERATING CENTRE', 'CODE TABLE 001033', 0, 0, 8),
    ('orig_subcenter', '001034', 'IDENTIFICATION OF ORIGINATING/GENERATING SUB-CENTRE', 'CODE TABLE 001034', 0, 0, 8),
    ('year', '004001', 'YEAR', 'YEAR', 0, 0, 12),
    ('month', '004002', 'MONTH', 'MONTH', 0, 0, 4),
    ('day', '004003', 'DAY', 'DAY', 0, 0, 6),
    ('hour', '004004', 'HOUR', 'HOUR', 0, 0, 5),
    ('minute', '004005', 'MINUTE', 'MINUTE', 0, 0, 6),
    ('seconds', '004007', 'SECONDS WITHIN A MINUTE (MICROSECOND ACCURACY)', 'SECOND', 6, 0, 26),
    ('prod_name', '017100', 'PRODUCT NAME', 'CCITT IA5', 0, 0, 64*8),
    ('wind_id', '048001', 'WIND RESULT ID', 'NUMERIC', 0, 0, 20),
    ('channel', '017001', 'ADM RECEIVER CHANNEL', "CODE TABLE 017001", 0, 0, 2),
    ('bin', '017003', 'HEIGHT BIN INDEX', 'NUMERIC', 0, 0, 5),
    ('lat', '005001', 'LATITUDE (HIGH ACCURACY)', 'DEGREE', 5, -9000000, 25),
    ('lon', '006001', 'LONGITUDE (HIGH ACCURACY)', 'DEGREE', 5, -18000000, 26),
    ('alt', '017010', 'HEIGHT BIN ALTITUDE', 'M', 3, -10000000, 26),
    ('azi', '005021', 'BEARING OR AZIMUTH', 'DEGREE TRUE', 2, 0, 16),
    ('elev', '007021', 'ELEVATION (SEE NOTE 2)', 'DEGREE', 2, -9000, 15),
    ('satrange', '017228', 'ADM SATELLITE RANGE OF HEIGHT BIN', 'M', 0, 380000, 18),
    ('dt', '048002', 'TIME DIFFERENCE', 'S', 0, 0, 13),
    ('binclass', '017145', 'ADM L2B BIN CLASSIFICATION FLAG', 'CODE TABLE 01745', 0, 0, 4),
    ('HLOS_vel_error', '017063', 'ADM HLOS VELOCITY ERROR', 'M/S', 2, 0, 15),
    ('HLOS_vel', '017062', 'ADM HLOS VELOCITY', 'M/S', 2, -32767, 16),
    ('validity', '017124', 'ADM WIND VALIDITY CODE', 'CODE TABLE 017124', 0, 0, 16),
    ('int_length', '017042', 'BIN INTEGRATION LENGTH', 'M', 0, 0, 26),
    ('dhlos_dP', '017130', 'DERIVATIVE WIND TO PRESSURE', 'M/S/PA', 3, -100000, 18),
    ('dhlos_dT', '017131', 'DERIVATIVE WIND TO TEMPERATURE', 'M/S/K', 2, -100000, 18),
    ('dhlos_drho', '017132', 'DERIVATIVE WIND TO BACKSCATTER', 'M/S', 2, -200000, 19),
    ('P', '007004', 'PRESSURE', 'PA', 1, 0, 21),
    ('T', '012001', 'TEMPERATURE/DRY-BULB TEMPERATURE', 'K', 2, 15000, 15),
    ('rho', '017020', 'BACK SCATTER (HIGH ACCURACY)', 'UNITLESS', 3, 500, 20),
    ('num_winds', '048003', 'NUM WINDS IN PROFILE', 'NUMERIC', 0, 0, 5),
    ('delrepl', '031001', 'DELAYED DESCRIPTOR REPLICATION FACTOR', 'NUMERIC', 0, 0, 8),
    ('extdelrepl', '031002', 'EXTENDED DELAYED DESCRIPTOR REPLICATION FACTOR', 'NUMERIC', 0, 0, 16),
    ]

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
    ('301192',[sat_id,                # satellite id number: 48 for ADM Aeolus
               instr_id,              # instrument id number: 130 for ALADIN
               orig_center,           # originating center: 97 for ESA
               orig_subcenter,        # orig. subcenter: 98 for ECMWF
               year, month, day,      # reference date (observation start)
               hour, minute, seconds, # reference time (observation start)
               prod_name],            # L2B_product_input_file
     "header information"),
    ('301193',[wind_id, # wind id number 
               channel, # channel: Mie=0 or Rayleigh=1
               bin,     # range bin number (1 is upper most bin)
               lat,     # Latitude Start
               lat,     # Latitude Stop
               lat,     # Latitude CoG
               lon,     # Longitude Start
               lon,     # Longitude Stop
               lon,     # Longitude CoG
               alt,     # Altitude Bottom
               alt,     # Altitude Top
               alt,     # Altitude VCoG
               azi,     # LOS_Azimuth
               elev,    # LOS_Elevation_of_Height_bin to bottom
               elev,    # LOS_Elevation_of_Height_bin to top
               elev,    # LOS_Elevation_of_Height_bin to vcog
               satrange, # Satellite_Range_of_Height_Bin to bottom
               satrange, # Satellite_Range_of_Height_Bin to top
               satrange, # Satellite_Range_of_Height_Bin to vcog
               dt,      # Timedelta_Start
               dt,      # Timedelta_Stop
               dt,      # Timedelta_CoG
               binclass,       # Observation_Type: Clear=0 or Cloud=1 or ...
               HLOS_vel_error, # Hlos_Error_Estimate
               HLOS_vel,       # HLOS Wind_Velocity
               validity,       # Validity_Flag: valid=0, invalid=1
               int_length,     # Integration_Length
               dhlos_dP,       # Rayleigh_Wind_to_Pressure
               dhlos_dT,       # Rayleigh_Wind_to_Temperature
               dhlos_drho,     # Rayleigh_Wind_to_Backscatter_ratio
               P,       # Reference_Pressure
               T,       # Reference_Temperature
               rho],    # Reference_Backscatter_Ratio
    "wind result information"),
    ('301194',[channel,   # channel: Mie=0 or Rayleigh=1
               binclass,  # Observation_Type: Clear=0 or Cloud=1 or ...
               num_winds, # number of winds in profile
               Replicator(24,[wind_id,]), # 24 repeats for wind_id
               ],
     "wind profile information"),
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
#              by this block: (1 or more)
#
# optional: Granularity: each retrieved wind profile will be described
#           by this block: (0 or more)

from pybufr_ecmwf.bufr_template import BufrTemplate

max_nr_of_winds = 3 # 175 # 3 # 175
max_nr_of_profiles = 2 # 8 # 2 # 8
template = BufrTemplate()
template.add_descriptor(D_301192) # 11 items
#template.add_descriptor(D_301193) # 31 items
#template.add_descriptor(D_301194) # 27 items
template.add_delayed_replic_descriptors(max_nr_of_winds,
                                        D_301193, extended=True) # 1 + 3*33 items
template.add_delayed_replic_descriptors(max_nr_of_profiles,
                                        D_301194, extended=True) # 1 + 2*27 items

# and use this BUFR template to create a test BUFR message
#
# see this script for an example:
#   example_programs/use_custom_tables_for_encoding.py

from pybufr_ecmwf.bufr_interface_ecmwf import BUFRInterfaceECMWF
bufr = BUFRInterfaceECMWF(verbose=True)

# fill sections 0, 1, 2 and 3
num_subsets = 1
bufr.fill_sections_0123(bufr_code_centre =  98, # ECMWF
                        bufr_obstype     =   3, # sounding
                        bufr_subtype     = 253, # L2B
                        bufr_table_local_version  =  2,
                        bufr_table_master         =  0,
                        bufr_table_master_version = 15,
                        bufr_code_subcentre = 0, # L2B processing facility
                        num_subsets = num_subsets,
                        bufr_compression_flag = 0)
                        # 64=compression/0=no compression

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
num_values = num_subsets*bufr.max_nr_expanded_descriptors
values = numpy.zeros(num_values, dtype=numpy.float64) # this is the default

# note: these two must be identical for now, otherwise the
# python to fortran interface breaks down. This also ofcourse is the
# cause of the huge memory use of cvals in case num_values is large.
num_cvalues = num_values
cvals  = numpy.zeros((num_cvalues, 80), dtype=numpy.character)
cvals_index = 0
repl_counts = []

for subset in range(num_subsets):
    # note that python starts counting with 0, unlike fortran,
    # so there is no need to take (subset-1)

    i = subset*exp_descr_list_length
    
    # fill the message with some dummy data

    # fill sat_id, instr_id, orig_center, orig_subcenter, Y,M,D,h,m,s
    for v in [48, 130, 97, 98, 2014, 3, 19, 14, 19, 05]: # fill the header
        values[i] = v
        i = i+1

    # fill prod_name
    txt = 'filename{}.txt'.format(subset)
    cvals[cvals_index,:] = ' '
    for ic,c in enumerate(txt):
        cvals[cvals_index,ic] = c

    values[i] = (cvals_index+1) * 1000 + len(txt)
    i = i+1
    cvals_index = cvals_index + 1
    
    # set actual delayed replication repeats
    values[i] = max_nr_of_winds
    i = i+1
    repl_counts.append(max_nr_of_winds)

    for j in range(max_nr_of_winds):
        # wind_id, channel, bin, lat_start, lat_stop, lat_cog,
        # lon_start, lon_stop, lon_cog, alt_bottom, alt_top, alt_vcog,
        # azi, elev_bot, elev_top, elev_vcog,
        # satrange_bottom, satrange_top, satrange_vcog,
        # dt_start, dt_stop, dt_cog, binclass,
        # HLOS_vel_error, HLOS_vel, validity, int_length,
        # dhlos_dP, dhlos_dT, dhlos_drho, P, T, rho
        for v in [j, 0, (j%24), 55.1, 55.3, 55.2,
                  5.1, 5.3, 5.2, 12000, 14000, 13000,
                  87., 37.5, 37.51, 37.52,
                  402.5e3, 403.5e3+127.*i, 404.5e3,
                  j*5, j*5+2, j*5+1, 0,
                  1.5, 33.5, 0, 85.,
                  22., 33., 12., 100500, 293.5, 1.05]: # fill wind section
            values[i] = v
            i = i+1

    # set actual delayed replication repeats
    values[i] = max_nr_of_profiles
    i = i+1
    repl_counts.append(max_nr_of_profiles)
    
    for j in range(max_nr_of_profiles):
        # channel, binclass, num_winds
        for v in [0, 0, 24]: # fill profile section
            values[i] = v
            i = i+1

        for k in range(24): # fill range bin ids
            values[i] = k+1
            i = i+1
    

# do the encoding to binary format
bufr.kdata = numpy.array(repl_counts)
print 'bufr.kdata = ',bufr.kdata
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
#print data

bob.close()

