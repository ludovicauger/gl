#!/usr/bin/env python
"""
Purpose: a tool to extract data from the miecore simplex algorithm
implementation, and visualise it, to help understand what is
happening inside it, and why it is not always converging.

Written by:  J. de Kloe, KNMI
Last change: 23-Aug-2011
"""

import os, sys, numpy
import matplotlib, matplotlib.pyplot
#  #[ build interface if needed

# check -fPIC compile setting in Makeoptions
fpic_found = False
for line in file('../Makeoptions'):
    if '-fPIC' in line: fpic_found = True
if not fpic_found:
    print 'ERROR: the -fPIC option is not specified in the Makeoptions file.'
    print 'ERROR: this may prevent the fortran-python interface to build!'
    print 'Please edit ../Makeoptions manually and add the -fPIC option'
    print 'to the F90FLAGS and CFLAGS variables, disable usage of the'
    print 'ee_cfi library and recompile'

src_file = 'python_interface_helper.F90'
so_file  = 'python_interface_helper.so'

if not os.path.exists(src_file):
    os.symlink(src_file+'_in',src_file)

if os.path.exists(so_file):
    mtime_src = os.stat(src_file).st_mtime
    mtime_so  = os.stat(so_file).st_mtime
    if mtime_src>mtime_so:
        # delete the f2py_build dir and the so file, and force a rebuild
        os.remove(so_file)

if not os.path.exists(so_file):
    cmd = '\\rm -rf f2py_dir'
    os.system(cmd)

    # NOTE: on my laptop at home the f77flags needs to be set
    #       but at my KNMI workstation this seems not required...
    f90_flags = '-fPIC -g -O1 -fno-second-underscore -Wall -C '+\
                '-std=f95 -fbounds-check'
    
    cmd = 'f2py --verbose --build-dir f2py_dir '+\
          '-m python_interface_helper '+\
          '--fcompiler=g95 '+\
          '--f77flags="'+f90_flags+'" '+\
          '--f90flags="'+f90_flags+'" '+\
          '-I./ -I../DataStructures -L../lib -lL2BP '+\
          '-c python_interface_helper.F90 '
    os.system(cmd)
    
#  #]
import python_interface_helper
#  #[ test the correct working of the interface
result1 = python_interface_helper.call_isnearzero(1.e-13)
result2 = python_interface_helper.call_isnearzero(1.e-14)
assert(result1 == 0)
assert(result2 == 1)

#print python_interface_helper.call_isnearzero(1.e-13)
#print python_interface_helper.call_isnearzero(1.e-14)
#  #]
#  #[ a few manual calls for testing the interface
#accd = numpy.zeros(20)
#accd[3]  = 3.5
#accd[15] = 4.5
#
#print 'in: accd = ',accd
#python_interface_helper.set_accdlocal(accd)
#
#tobs = numpy.ones(16)*2.
#python_interface_helper.call_obscurationcorrection(tobs)
#
#accd2 = python_interface_helper.get_accdlocal()
#print 'out: accd2 = ',accd2
#  #]
#  #[ global constants
numUsefulACCDCols = 16
numACCDCols       = 20
VerbosityError  = 0 # report error only
VerbosityWarn   = 1 # report errors and warnings
VerbosityReport = 2 # report much more
no_error = 0
#  #]
#  #[ algorithm settings
ChoosenVerbosity   = VerbosityReport
StartFWHM          = 5.1
ResErrThresh       = 0.001
MaxItLorFit        = 30
FWHMUpThresh       = 2.3
FWHMLoThresh       = 1.5
PeakHeightUpThresh = 1.6
PeakHeightLoThresh = 0.9
PeakLocThresh      = 1.0
NonLinOptThresh    = 0.01
MaxItNonLinOpt     = 20
NumSpecSubSamp     = 5
tobs               = numpy.ones(numUsefulACCDCols)*1.05

# this switch enables tripod-obscuration correction for measurements
# (it is not needed for internal reference pulses!)
isMeas             = False

# This number is hardcoded for this test. It will be taken 
# from the Aux_Par_2B parameter file for the real processing
weight_col20 = 1.
#  #]
#  #[ define testdata

# TestCaseDoritGood.dat
accd_good_case = numpy.array([0, 0, 22, 32, 42, 59, 96, 200, 647, 2089,
                              1598, 435, 144, 86, 54, 37, 28, 24, 0, 0],
                             dtype=numpy.float)
accd_bad_case  = numpy.array([0, 0, 21, 32, 42, 62, 93, 195, 651, 2034,
                              1608, 436, 147, 84, 50, 38, 27, 23, 0, 0],
                             dtype=numpy.float)
accd_simple_case = numpy.zeros(20, dtype=numpy.float)
accd_simple_case[3] =  6000
accd_simple_case[4] = 10000
accd_simple_case[5] =  6000

# print accd_good_case
# print accd_bad_case
# print accd_simple_case

#  #]

class MieCore:
    def __init__(self):
        self.results = {}
    def iterativeoptsearch_1(self):
        #  #[ call to original fortran code
        (NumIt, FWHM, ResErr) = python_interface_helper.\
               call_iterativeoptsearch(StartFWHM, ResErrThresh,
                                       MaxItNonLinOpt, NumSpecSubSamp, 
                                       MaxItLorFit, NonLinOptThresh,
                                       ChoosenVerbosity)
        return (NumIt, FWHM, ResErr)
        #  #]
    def iterativeoptsearch_2(self):
        #  #[ call to disected python code

        #(NumIt, FWHM, ResErr) = python_interface_helper.\
        #       call_iterativeoptsearch(StartFWHM, ResErrThresh,
        #                               MaxItNonLinOpt, NumSpecSubSamp, 
        #                               MaxItLorFit, NonLinOptThresh,
        #                               ChoosenVerbosity)

        # define local arrays
        fieldf_j       = numpy.zeros(numACCDCols)
        fieldf_jsquare = numpy.zeros(numACCDCols)
        f_jy_j         = numpy.zeros(numACCDCols)
        vertices       = numpy.zeros([3,2],dtype=numpy.float)
        vertices_lin   = numpy.zeros(6,dtype=numpy.float)
        funcvalues     = numpy.zeros(3,dtype=numpy.float)

        dummy1 = 1.0 # dummy peak height
        dummy0 = 0.0 # dummy offset and y_j
        com = python_interface_helper.get_com()
        for j in range(3,18+1):
            fieldf_j[j]  = python_interface_helper.\
                           call_subsamplesf_j(com, dummy1,
                                              StartFWHM,
                                              dummy0, dummy0,
                                              NumSpecSubSamp, j )
        self.results['field_j'] = fieldf_j

        # Loop over alternating linear/non-linear approach
        tmpResError = 1.0
        NumIt = 0
        tmpFWHM = StartFWHM

        com = com - 3.0
        python_interface_helper.set_com(com)

        interation_data = {}
        outer_loop_count = 0
        while ( (tmpResError > ResErrThresh) and 
                (NumIt < MaxItLorFit)           ):
            outer_loop_count += 1
            print 'outer linear loop: ',outer_loop_count
            
            tmpcom = com + 3.0

            for j in range(3,18+1):
                fieldf_j[j] = python_interface_helper.\
                              call_subsamplesf_j(tmpcom, dummy1,
                                                 tmpFWHM,
                                                 dummy0, dummy0,
                                                 NumSpecSubSamp, j )

            # prepare linear equation system
            accdLocal = python_interface_helper.get_accdlocal()
            fieldf_jsquare[3:18+1] = fieldf_j[3:18+1]**2
            f_jy_j[3:18+1] = accdLocal[3:18+1] * fieldf_j[3:18+1]
            sumf_j       = numpy.sum(fieldf_j[3:18+1])
            sumf_jsquare = numpy.sum(fieldf_jsquare[3:18+1])
            sumy_j       = numpy.sum(accdLocal[3:18+1])
            sumy_jf_j    = numpy.sum(f_jy_j[3:18+1])
            
            # solve linear equation
            peakHeightLocal = (16.0 * sumy_jf_j - sumf_j * sumy_j) / \
                              (16.0 * sumf_jsquare - sumf_j * sumf_j)
            offsetLocal = (sumy_j / 16.0) - (sumf_j / 16.0)*peakHeightLocal 
            if (ChoosenVerbosity >= VerbosityReport):
                print "Solution linear equation "
                print "peakHeightLocal = ", peakHeightLocal
                print "offsetLocal     = ", offsetLocal

            # save as global variables
            python_interface_helper.set_peakheightlocal(peakHeightLocal)
            python_interface_helper.set_offsetlocal(offsetLocal)

            # Prepare input vertices and function values
            vertices[1-1,1-1] = com
            vertices[1-1,2-1] = tmpFWHM
            vertices[2-1,1-1] = 1.1 * com
            vertices[2-1,2-1] = tmpFWHM
            vertices[3-1,1-1] = com
            vertices[3-1,2-1] = 1.1 * tmpFWHM

            # calc. the 3 residuals at the simplex edges
            funcvalues[1-1] = python_interface_helper.\
                              call_targetfunc(vertices[1-1,1-1],
                                              vertices[1-1,2-1],
                                              NumSpecSubSamp)
            funcvalues[2-1] = python_interface_helper.\
                              call_targetfunc(vertices[2-1,1-1],
                                              vertices[2-1,2-1],
                                              NumSpecSubSamp)
            funcvalues[3-1] = python_interface_helper.\
                              call_targetfunc(vertices[3-1,1-1],
                                              vertices[3-1,2-1],
                                              NumSpecSubSamp)

            if (ChoosenVerbosity >= VerbosityReport):
                print " input vertices and function values"
                print " funcvalues = ", funcvalues
                print " vertices   = ", vertices

            vertices_lin[:3] = vertices[:,0]
            vertices_lin[3:] = vertices[:,1]
            python_interface_helper.\
                   call_simplex(vertices_lin, funcvalues,
                                NonLinOptThresh, NumSpecSubSamp, 
                                MaxItNonLinOpt)
            vertices[:,0] = vertices_lin[:3]
            vertices[:,1] = vertices_lin[3:]
            

            # Find best new vertice in array of vertices
            (good, worse, worst) = \
                   python_interface_helper.call_findgoodworst(funcvalues)
            print '(good, worse, worst) = ', (good, worse, worst)
            
            com = vertices[good-1, 1-1]
            python_interface_helper.set_com(com)
            
            tmpFWHM = vertices[good-1, 2-1]
            # set new residual error
            tmpResError = funcvalues[good-1]
            NumIt = NumIt + 1
            if (ChoosenVerbosity >= VerbosityReport):
                print " output of simplex iteration"
                print " tmpResError        = ", tmpResError
                print " NumIt              = ", NumIt

            interation_data[NumIt] = {'vertices':vertices,
                                      'funcvalues':funcvalues,
                                      'peakHeightLocal':peakHeightLocal,
                                      'offsetLocal':offsetLocal,
                                      'com':com,
                                      'tmpFWHM':tmpFWHM}
        
        FWHM = tmpFWHM
        ResErr = tmpResError 
        # (NumIt, FWHM, ResErr) = (0,0.,0.)
        self.results['interation_data'] = interation_data

        return (NumIt, FWHM, ResErr)
        #  #]
    def run_miecore_1(self,accd):
        #  #[ call to original fortran code

        (PeakLoc, FWHM,
         Offset, OffsetSub,
         PeakHeight, ValFlag, ResErr,
         NumIt, error_flag) = \
         python_interface_helper.\
         call_computemieresponse(ChoosenVerbosity, StartFWHM, 
                                 ResErrThresh,MaxItLorFit, FWHMUpThresh, 
                                 FWHMLoThresh, PeakHeightUpThresh,
                                 PeakHeightLoThresh, PeakLocThresh,
                                 NonLinOptThresh, MaxItNonLinOpt,
                                 NumSpecSubSamp, tobs, accd,
                                 isMeas, weight_col20)

        self.results['PeakLoc']    = PeakLoc
        self.results['FWHM']       = FWHM
        self.results['Offset']     = Offset
        self.results['OffsetSub']  = OffsetSub
        self.results['PeakHeight'] = PeakHeight
        self.results['ValFlag']    = ValFlag
        self.results['ResErr']     = ResErr
        self.results['NumIt']      = NumIt
        self.results['error_flag'] = error_flag
        #  #]        
    def run_miecore_2(self,accd):
        #  #[ call to disected python code
        
        # Check input
        #if (ChoosenVerbosity >= VerbosityReport):
        #    print "Input accd line"
        #    print "accdLocal = ", accd

        if ( python_interface_helper.call_isnearzero(numpy.sum(accd)) or
             python_interface_helper.call_isnearzero(numpy.sum(tobs)) or
             (NumSpecSubSamp <= 0) ):
            print "ERROR: mieresponse: sum(accd) or sum(tobs) is near zero"
            print "ERROR: or NumSpecSubSamp<=0"
            sys.exit(1)

        # step 1
        OffsetSub = python_interface_helper.\
                    call_offsetsubtraction(accd, weight_col20)

        accd_1 = python_interface_helper.get_accdlocal()

        # Check step 1
        #if (ChoosenVerbosity >= VerbosityReport):
        #    print "step 1"
        #    print "accdLocal = ", accd_1

        # step 2 : tobs correction
        if (isMeas):
            python_interface_helper.call_obscurationcorrection(tobs)

        accd_2 = python_interface_helper.get_accdlocal()

        # Check step 2
        #if (isMeas):
        #    if (ChoosenVerbosity >= VerbosityReport):
        #        print "step 2"
        #        print "accdLocal = ", accd_2

        # step 3
        python_interface_helper.call_correctbackground()

        accd_3 = python_interface_helper.get_accdlocal()
        miny_3, maxy_3 = python_interface_helper.get_miny_maxy()
        
        # Check step 3
        #if (ChoosenVerbosity >= VerbosityReport):
        #    print "step 3"
        #    print "accdLocal = ", accd_3
        #    #      numpy.array(python_interface_helper.get_accdlocal(),
        #    #                  dtype=numpy.int)
        #    print "miny,maxy = ", miny_3, maxy_3 


        # Check if steps 1 to 3 have ruined our input
        if python_interface_helper.call_isnearzero(numpy.sum(accd_3)):
            print "ERROR:mieresponse: sum(accdLocal) is near zero"
            sys.exit(1)
            
        # step 4: normalyse the curve to have max of 1
        # maxj will now point to the index of the element having value 1
        error_flag = python_interface_helper.call_dividebylargest()
        if error_flag != no_error:
            print 'ERROR in call_dividebylargest:'
            print 'error_flag = ',error_flag
            sys.exit(1)

        accd_4 = python_interface_helper.get_accdlocal()

        miny_4, maxy_4 = python_interface_helper.get_miny_maxy()
        maxj_4 = python_interface_helper.get_maxj()
        # Check step 4
        #if (ChoosenVerbosity >= VerbosityReport):
        #    print "step 4"
        #    print "accdLocal = ", accd_4
        #    print "miny, maxy, maxj = ", miny_4, maxy_4, maxj_4

        # step 5
        python_interface_helper.call_findstartpeakloc()

        accd_5 = python_interface_helper.get_accdlocal()

        com_5 = python_interface_helper.get_com()
        
        # Check step 5
        #if (ChoosenVerbosity >= VerbosityReport):
        #    print "step 5"
        #    print "accdLocal = ", accd_5
        #    print "com       = ", com_5

        # step 6
        if (ChoosenVerbosity >= VerbosityReport):
            print "step 6"

        #call to original fortran code
        #(NumIt, FWHM, ResErr) = self.iterativeoptsearch_1()

        # call to disected python code
        (NumIt, FWHM, ResErr) = self.iterativeoptsearch_2()

        #print '(NumIt, FWHM, ResErr) = ',(NumIt, FWHM, ResErr)

        PeakLoc = python_interface_helper.get_com() + 3.0
        #print 'PeakLoc = ', PeakLoc
        
        # step 7
        maxj_7 = python_interface_helper.get_maxj()
        PeakDiff = numpy.abs(PeakLoc - maxj_7)
        # print 'PeakDiff = ',PeakDiff

        peakHeightLocal = python_interface_helper.get_peakheightlocal()
        
        ValFlag = False
        if ( (PeakHeightLoThresh < peakHeightLocal)    and
             (peakHeightLocal    < PeakHeightUpThresh) and
             (FWHMLoThresh       < FWHM)               and
             (FWHM               < FWHMUpThresh)       and
             (PeakDiff           < PeakLocThresh)         ):
            ValFlag = True

        if not ValFlag:
            if (ChoosenVerbosity >= VerbosityReport):
                print "step 7"
                print "peak height lower threshold: ", (PeakHeightLoThresh < peakHeightLocal)
                print "peak height upper threshold: ", (peakHeightLocal < PeakHeightUpThresh)
                print "FWHM lower threshold       : ", (FWHMLoThresh < FWHM)
                print "FWHM upper threshold       : ", (FWHM < FWHMUpThresh)
                print "peak location threshold    : ", (PeakDiff < PeakLocThresh)

        # step 8
        miny_8, maxy_8 = python_interface_helper.get_miny_maxy()
        offsetLocal    = python_interface_helper.get_offsetlocal()
        Offset     = offsetLocal + miny_8
        PeakHeight = peakHeightLocal * maxy_8
        

        # store all the intermediate and final results
        self.results['accd_1'] = accd_1
        self.results['accd_2'] = accd_2
        self.results['accd_3'] = accd_3
        self.results['accd_4'] = accd_4
        self.results['accd_5'] = accd_5
        self.results['OffsetSub']       = OffsetSub
        self.results['miny_3']          = miny_3
        self.results['maxy_3']          = maxy_3
        self.results['miny_4']          = miny_4
        self.results['maxj_4']          = maxj_4
        self.results['com_5']           = com_5
        self.results['NumIt']           = NumIt
        self.results['FWHM']            = FWHM
        self.results['ResErr']          = ResErr
        self.results['PeakLoc']         = PeakLoc
        self.results['PeakDiff']        = PeakDiff
        self.results['maxj_7']          = maxj_7
        self.results['ValFlag']         = ValFlag
        self.results['peakHeightLocal'] = peakHeightLocal
        self.results['miny_8']          = miny_8
        self.results['maxy_8']          = maxy_8
        self.results['offsetLocal']     = offsetLocal
        self.results['Offset']          = Offset
        self.results['PeakHeight']      = PeakHeight

    #  #] 
    def contour_plot_targetfunc(self,fig,ax,iter=1,overplot=False,color='red'):
        #  #[
        num_peakloc_points = 101 # 51 # 101
        num_FWHM_points    = 101 # 31 # 101
        peakloc_range      = [0.,21.]
        FWHM_range         = [1.,3.]
        #zoom = False
        zoom = True
        
        #print "self.results['interation_data']  = ",\
        #      self.results['interation_data'] 

        peakloc_array = numpy.linspace(peakloc_range[0],peakloc_range[1],
                                       num_peakloc_points)
        FWHM_array    = numpy.linspace(FWHM_range[0],FWHM_range[1],
                                       num_FWHM_points)
        residual_2d_array = numpy.zeros([num_peakloc_points,num_FWHM_points])

        # BEWARE: peakHeightLocal, offsetLocal and accdLocal
        # are hidden inputs passed to targetfunc as globals!
        # python_interface_helper.set_peakheightlocal(1.)

        #peakHeightLocal = self.results['peakHeightLocal']
        peakHeightLocal = self.results['interation_data'][iter]['peakHeightLocal']
        python_interface_helper.set_peakheightlocal(peakHeightLocal)
        offsetLocal = self.results['interation_data'][iter]['offsetLocal']
        python_interface_helper.set_offsetlocal(offsetLocal)
        
        
        for (i,tmp_peakloc) in enumerate(peakloc_array):
            for (j,tmp_FWHM) in enumerate(FWHM_array):
                f = python_interface_helper.\
                    call_targetfunc(tmp_peakloc-3.,tmp_FWHM,NumSpecSubSamp)
                # print 'loc = %f fwhm = %f f = %f' % (tmp_peakloc,tmp_FWHM,f)
                residual_2d_array[i,j] = f

        if zoom:
            levels = numpy.linspace(0.0,1.5,51)
        else:
            levels = numpy.linspace(0.,3.5,21)

        x = numpy.outer(peakloc_array,numpy.ones(num_FWHM_points))
        y = numpy.outer(numpy.ones(num_peakloc_points),FWHM_array)
        z = residual_2d_array

        if not overplot:
            cs = ax.contourf(x,y,z,levels=levels)
            ax.contour(x,y,z,colors='black',linestyle='--',levels=levels)

            # cbar = fig.colorbar(cs)
            asp = 25 # define thickness of the colorbar (default=20)
            cbar = fig.colorbar(cs,
                                ax=ax,
                                orientation='horizontal',
                                aspect=asp)
            # pad=0.3) # shift downward
            # shrink=0.5))
            
            ax.set_xlabel('PeakLocation')
            ax.set_ylabel('FWHM')
        else:
            ax.contour(x,y,z,colors='green',linestyle='--',levels=levels)

        vertices   = self.results['interation_data'][iter]['vertices']
        funcvalues = self.results['interation_data'][iter]['funcvalues']

        ax.plot(numpy.array([vertices[0,0],vertices[1,0],vertices[2,0],vertices[0,0]])+3,
                numpy.array([vertices[0,1],vertices[1,1],vertices[2,1],vertices[0,1]]),
                color=color,marker='o',markersize=1.5)
        
        com     = self.results['interation_data'][iter]['com']
        tmpFWHM = self.results['interation_data'][iter]['tmpFWHM']
        ax.plot([com+3],[tmpFWHM],color=color,marker='s')
        
        if zoom:
            ax.set_xlim(9.5,11)
            ax.set_ylim(2.,2.8)
        #  #]        
    def plot_results(self, ax, label_txt, color='black',
                     overplot=False, iter=1):
        #  #[

        x = numpy.linspace(1,20,20)
        if not overplot:
            ax.plot(x,self.results['accd_4'],marker='o',color=color,
                    label='accd signal: '+label_txt)
            # ax.plot(x,self.results['accd_5'],marker='+',color='red',linestyle='--')

            ax.axhline(y=0,color='green',linestyle=':')
            # ax.axvline(x=10.5,color='green',linestyle=':')

            ax.set_xlabel('accd index')
            ax.set_ylabel('normalised accd signal')

        dummy1 = 1.0 # dummy peak height
        dummy0 = 0.0 # dummy offset and y_j
        #com = python_interface_helper.get_com()
        com  = self.results['interation_data'][iter]['com']
        com = com + 2.0
        fwhm = self.results['interation_data'][iter]['tmpFWHM']

        #peakHeightLocal = self.results['peakHeightLocal']
        #offsetLocal     = self.results['offsetLocal']
        
        fieldf_j = numpy.zeros(numACCDCols)
        for j in range(3,18+1):
            fieldf_j[j]  = python_interface_helper.\
                           call_subsamplesf_j(com, dummy1,
                                              fwhm,
                                              dummy0, dummy0,
                                              NumSpecSubSamp, j )

        # ax.plot(x,self.results['field_j'],marker='+',color=color,
        ax.plot(x,fieldf_j,marker='+',color=color,
                linestyle=':',label='field_j: '+str(iter))

        ax.axvline(x=self.results['PeakLoc'],color=color,linestyle='-')

        peakHeightLocal = self.results['peakHeightLocal']
        offsetLocal     = self.results['offsetLocal']
        ax.set_title('peakheight = %f offset = %f' %
                     (peakHeightLocal, offsetLocal))
        
        #  #]
    def print_results(self):
        #  #[ print some numbers
        items_to_print = ['accd_4','PeakLoc','NumIt','FWHM','ResErr']
        for i in items_to_print:
            print i+': ',self.results[i]

        if not self.results['ValFlag']:
            print "RESULT IS NOT VALID; reason(s):"
            peakHeightLocal = self.results['peakHeightLocal']
            FWHM            = self.results['FWHM']
            PeakDiff        = self.results['PeakDiff']
            if not (PeakHeightLoThresh < peakHeightLocal):
                print "peak height lower threshold check: failed"
                print 'lower threshold: ',PeakHeightLoThresh
                print 'found value:     ',peakHeightLocal
            if not (peakHeightLocal < PeakHeightUpThresh):
                print "peak height upper threshold check: failed"
                print 'upper threshold: ',PeakHeightUpThresh
                print 'found value:     ',peakHeightLocal
            if not (FWHMLoThresh < FWHM):
                print "FWHM lower threshold check       : failed"
                print 'lower threshold: ',FWHMLoThresh
                print 'found value:     ',FWHM
            if not (FWHM < FWHMUpThresh):
                print "FWHM upper threshold check       : failed"
                print 'upper threshold: ',FWHMUpThresh
                print 'found value:     ',FWHM
            if not (PeakDiff < PeakLocThresh):
                print "peak location threshold          : failed"
                print 'upper threshold: ',PeakLocThresh
                print 'found value:     ',PeakDiff

        #  #]
        
# do the main test
# accd = accd_simple_case
accd = accd_good_case
#accd = accd_bad_case

mc_good = MieCore()
mc_bad  = MieCore()
#mc_good.run_miecore_1(accd_good_case)
mc_good.run_miecore_2(accd_good_case)
mc_bad.run_miecore_2(accd_bad_case)

print 50*'='
print "results:"
print 50*'='

mc_good.print_results()
mc_bad.print_results()

plotfile = 'accd_plot.png'

fig = matplotlib.pyplot.figure()
ax1 = fig.add_subplot(3,1,1)
ax2 = fig.add_subplot(3,1,2)
ax3 = fig.add_subplot(3,1,3)

use_A4 = True
if use_A4:
    # dpi=80 # default is 80
    # see: http://en.wikipedia.org/wiki/ISO_216
    # A4_width  = 210 mm; A4_height = 297 mm
    inch_to_mm = 25.4000508 # mm/inch.
    mm_to_inch = 1./inch_to_mm # mm/inch. = 0.0393700787401575
    fig_width  = 150*mm_to_inch 
    fig_height = 200*mm_to_inch 
    fig.set_size_inches(fig_width,fig_height)

max_it_good = mc_good.results['NumIt']
max_it_bad  = mc_bad.results['NumIt']

for i in [1,max_it_good]:
    mc_good.plot_results(ax1,'good case',color='blue',iter=i,overplot=(i!=1))
for i in [1,max_it_bad]:
    mc_bad.plot_results(ax1,'bad case',color='red',iter=i,overplot=(i!=1))

mc_good.contour_plot_targetfunc(fig,ax2,iter=1,color='yellow')
mc_bad.contour_plot_targetfunc(fig,ax2,iter=1,overplot=True,color='red')

mc_good.contour_plot_targetfunc(fig,ax3,iter=max_it_good,color='yellow')
mc_bad.contour_plot_targetfunc(fig,ax3,iter=max_it_bad,overplot=True,color='red')

ax1.set_xlim(0.5,20.5)
ax1.set_ylim(-0.05,1.05)
fontsize=6
fp = matplotlib.font_manager.FontProperties(size=fontsize)
#ax1.legend(prop=fp,loc='center right')
ax1.legend(prop=fp,loc='upper right')

#print dir(ax.xaxis)
ax1.xaxis.set_ticks([1,5,10,15,20])

fig.savefig(plotfile)
os.system('xv '+plotfile)
print 50*'='
print "test done"
print 50*'='
