#!/usr/bin/env python

import sys

Num_BRC = 10
Num_Meas_per_BRC = [14,14,14,14,14,20,20,20,20,20]

max_num_meas_per_BRC = 0
for i in range(1,Num_BRC+1):
    if Num_Meas_per_BRC[i-1]>max_num_meas_per_BRC:
        max_num_meas_per_BRC = Num_Meas_per_BRC[i-1]

print 'max_num_meas_per_BRC = ',max_num_meas_per_BRC
#sys.exit(1)

def brc_and_meas_to_generic_index(ibrc,imeas):
    igeneric = (ibrc-1)*max_num_meas_per_BRC+(imeas-1)
    return igeneric

def generic_to_brc_and_meas_index(igeneric):
    ibrc  = int(igeneric/max_num_meas_per_BRC)+1
    imeas = igeneric - (ibrc-1)*max_num_meas_per_BRC + 1
    return (ibrc,imeas)

def increment_generic_index(igeneric):
    (ibrc,imeas) = generic_to_brc_and_meas_index(igeneric)
    imeas += 1
    if imeas > Num_Meas_per_BRC[ibrc-1]:
        imeas = 1
        ibrc += 1
    return brc_and_meas_to_generic_index(ibrc,imeas)

def check_if_merge_is_possible(ibrc1,imeas1,ibrc2,imeas2):
    # some sanity checks
    if ibrc1>Num_BRC:
        print '(ibrc1,imeas1,ibrc2,imeas2) = ',(ibrc1,imeas1,ibrc2,imeas2)
        raise IOError
    if ibrc2>Num_BRC:
        print '(ibrc1,imeas1,ibrc2,imeas2) = ',(ibrc1,imeas1,ibrc2,imeas2)
        raise IOError

    # dummy distance
    gen_index1 = brc_and_meas_to_generic_index(ibrc1,imeas1)
    gen_index2 = brc_and_meas_to_generic_index(ibrc2,imeas2)
    
    if abs(gen_index2-gen_index1)>(max_num_meas_per_BRC*4+11): return False
    return True

for ibrc in range(1,Num_BRC+1):
    nmeas = Num_Meas_per_BRC[ibrc-1]
    for imeas in range(1,nmeas+1):
        igeneric = brc_and_meas_to_generic_index(ibrc,imeas)
        igeneric_incr = increment_generic_index(igeneric)
        i,j = generic_to_brc_and_meas_index(igeneric)
        ibrc_incr,imeas_incr = generic_to_brc_and_meas_index(igeneric_incr)
        print 'ibrc,imeas,igeneric,:,ibrc_incr,imeas_incr,incr(igeneric), = ',\
              ibrc,imeas,igeneric,' : ',ibrc_incr,imeas_incr,igeneric_incr
        if ibrc!=i:
            print 'ERROR !!! ibrc .ne. i'
            sys.exit(1)
        if imeas!=j:
            print 'ERROR !!! imeas .ne. j'
            sys.exit(1)

print '='*50

# inspect the geolocation and rangebin definitions
# to see which BRCs and Measurements can be combined

reference_BRC_Meas = (1,1)
reference_generic_index = brc_and_meas_to_generic_index(1,1)
max_generic_index = brc_and_meas_to_generic_index(Num_BRC,
                                                  Num_Meas_per_BRC[Num_BRC-1])

merge_results = []

while reference_generic_index <= max_generic_index:
    # compare BRC,Meas pair with a next pair, increment the indices,
    # then compare again, etc.,
    # and continue this as long as they can be combined
    generic_index_to_test = increment_generic_index(reference_generic_index)
    generic_index_that_can_be_merged = reference_generic_index

    while generic_index_to_test <= max_generic_index:
        print( ('reference_generic_index %i generic_index_to_test %i '+\
                'generic_index_that_can_be_merged %i') % \
               (reference_generic_index,generic_index_to_test,
                generic_index_that_can_be_merged) )
        
        # check merge criteria (for now take max. allowed distance into account)
        ibrc1,imeas1 = generic_to_brc_and_meas_index(reference_generic_index)
        ibrc2,imeas2 = generic_to_brc_and_meas_index(generic_index_to_test)
        if check_if_merge_is_possible(ibrc1,imeas1,ibrc2,imeas2):
            print 'merge is possible'
            generic_index_that_can_be_merged = generic_index_to_test
            generic_index_to_test = \
                    increment_generic_index(generic_index_to_test)
        else:
            print 'merge NOT possible'
            break

    # now generic_index_to_test points to a BRC,Meas pair that cannot be merged
    # store the result
    ibrc1,imeas1 = generic_to_brc_and_meas_index(reference_generic_index)
    ibrc2,imeas2 = generic_to_brc_and_meas_index(\
                                        generic_index_that_can_be_merged)
    merge_results.append(((ibrc1,imeas1),(ibrc2,imeas2)))

    # now set the reference to the failing BRC and loop again
    reference_generic_index = generic_index_to_test

print '='*50
print 'merge_results          = ',merge_results
print '='*50
print 'expected merge_results =  '+\
      '[((1, 1), (5, 12)), ((5, 13), (10, 4)), ((10, 5), (10, 20))]'
print '='*50
