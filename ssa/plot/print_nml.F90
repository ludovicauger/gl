SUBROUTINE print_nml(KOUT, CDNAME)

#include "tsmbkind.h"

USE YOMSSA
USE YOMSUR   , ONLY : RMXHSG
USE YOMSST


IMPLICIT NONE

INTEGER_M,          intent(in) :: KOUT
character(len=*), intent(in) :: CDNAME

#include "namssa.h"

! === END OF INTERFACE BLOCK ===
write(KOUT,'(//1x,a)') CDNAME//' follows:'
!--      write(KOUT,nml=NAMSSA)
write(KOUT,*)

write(KOUT,"(' Analysis type : C_SSA_type=',a)") C_SSA_type
write(KOUT,&
     &"(' Analysis time & date : NANTIM=',i8.6,&
     &2x,', NANDAT=',i8.8)") NANTIM, NANDAT
write(KOUT,"(' Backward time margin : NTBMAR=',i12)")NTBMAR
write(KOUT,"('  Forward time margin : NTFMAR=',i12)")NTFMAR
write(KOUT,"(' Analysis class : NANCLASS=',i5)") NANCLASS
write(KOUT,"(' Analysis type : NANTYPE=',i5)") NANTYPE
write(KOUT,"(' Experiment name : CNMEXP=',a)") CNMEXP
write(KOUT,"(' Output filename : C_logfile=',a)") trim(C_logfile)
write(KOUT,"(' File for F.G. fields     : C_fg_fields=',a)")trim(C_fg_fields)
write(KOUT,"(' File for orography       : C_orography=',a)")trim(C_orography)
write(KOUT,&
     &"(' File for persistence     : C_persistence=',a)")&
     &trim(C_persistence)
write(KOUT,"(' File for climate         : C_climate=',a)")trim(C_climate)
write(KOUT,&
     &"(' File for input CMA       : C_cmafile_in=',a)")&
     &trim(C_cmafile_in)
write(KOUT,&
     &"(' File for output CMA      : C_cmafile_out=',a)")&
     &trim(C_cmafile_out)
write(KOUT,&
     &"(' File for output fields   : C_output_field=',a)")&
     &trim(C_output_field)   
write(KOUT,"(' Write C_output_field -file : L_plotfields=',&
     &L10)") L_plotfields

write(KOUT,&
     &"(' File for FDB-output      : C_fdb_output=',a)")&
     &trim(C_fdb_output)
write(KOUT,"(' Write C_fdb_output -file    : L_fdb=',L10)") L_fdb

write(KOUT,"(' File for obs. plot data  : C_plotdata=',a)")trim(C_plotdata)
write(KOUT,"(' Write C_plotdata -file     : L_plotobs=',L10)") L_plotobs

write(KOUT,"(' Work with expanded grid : L_expanded_grid=',&
     &L10)") L_expanded_grid
write(KOUT,"(' GRIB I/O debug level : Ngrib_debug=',i5)") Ngrib_debug
write(KOUT,"(' Model identification [KSEC1(3)] : model_id=',&
     &i5,' (alter if > 0)')") model_id
write(KOUT,"(' No. of bits used to encode a value [KSEC2(4)]: ',&
     &' Ngrib_encode_bits=',i5,' (alter if >= 8)')") &
     &Ngrib_encode_bits

write(KOUT,"(' Observation area:')")
write(KOUT,"('   Northern latitude : OBNLAT=',f12.3)")OBNLAT
write(KOUT,"('   Southern latitude : OBSLAT=',f12.3)")OBSLAT
write(KOUT,"('   Western longitude : OBWLON=',f12.3)")OBWLON
write(KOUT,"('   Eastern longitude : OBELON=',f12.3)")OBELON

write(KOUT,"(' Rejection limits : Nreject_limits=',10i3)")Nreject_limits

write(KOUT,"(' Precipitation periods : RMIN_period=',f12.3,&
     &', RMAX_period=',f12.3)") RMIN_period, RMAX_period

write(KOUT,"(' Use snow depth obs. : L_use_sdepth_obs=',&
     &L10)") L_use_sdepth_obs
write(KOUT,"(' Use snowfall obs.   : L_use_sfall_obs=',&
     &L10)") L_use_sfall_obs 
write(KOUT,"(' Use T2M obs.        : L_use_t2m_obs=',L10)") L_use_t2m_obs
write(KOUT,"(' Use RH2M obs.       : L_use_rh2m_obs=',L10)") L_use_rh2m_obs

write(KOUT,"(' Use F.G. input field (snow) : L_use_fg_field=',&
     &L10)") L_use_fg_field

write(KOUT,"(' Perform analysis in snow depth : L_SNOW_DEPTH_ANA=',&
     &L10)") L_SNOW_DEPTH_ANA

write(KOUT,"(' Use snow depth climatology : L_USE_SNOW_CLIMATE=',&
     &L10)") L_USE_SNOW_CLIMATE

write(KOUT,"(' Extensive debugging output  : L_debug=',L10)") L_debug

write(KOUT,"(' Apply melting (snow analysis) : L_use_melting=',&
     &L10)") L_use_melting

write(KOUT,"(' Write feedback to output CMA : L_feedback=',L10)") L_feedback

write(KOUT,"(' Print fields from a given range : L_field_print=',&
     &L10)") L_field_print

write(KOUT,"('   Northern latitude : RDINLAT=',f12.3)")RDINLAT
write(KOUT,"('   Southern latitude : RDISLAT=',f12.3)")RDISLAT
write(KOUT,"('   Western longitude : RDIWLON=',f12.3)")RDIWLON
write(KOUT,"('   Eastern longitude : RDIELON=',f12.3)")RDIELON

write(KOUT,"(' Print influencing obs/fields, ',&
     &'if ABS(target_value) >= RDINCTOL =',f12.3)") RDINCTOL
write(KOUT,"('   Northern latitude : RDINCNLAT=',f12.3)")RDINCNLAT
write(KOUT,"('   Southern latitude : RDINCSLAT=',f12.3)")RDINCSLAT
write(KOUT,"('   Western longitude : RDINCWLON=',f12.3)")RDINCWLON
write(KOUT,"('   Eastern longitude : RDINCELON=',f12.3)")RDINCELON

write(KOUT,"(' Take land/sea mask from climate : ',&
     &'LSMASK_from_climate=',L10)") LSMASK_from_climate

!234567890c234567890c234567890c234567890c234567890c234567890c234567890--
write(KOUT,"(' Perform analysis difference calculations with ',&
     &' a given reference field : L_use_reference=',L10)")&
     &L_use_reference
write(KOUT,"(' File for reference field : C_reference=',a)")trim(C_reference)

write(KOUT,"(' Write MetView geostationary files : L_geo=',L10)") L_geo
write(KOUT,"(' Form ice over sea : L_makeice=',L10)") L_makeice

write(KOUT,"(' Activate pointwise O/I-scheme : L_OI=',L10)") L_OI

write(KOUT,"(' No. of closest obs. to include in O/I : ',&
     &'N_OISET=',i5)") N_OISET

write(KOUT,"(' SigmaB = ',f12.3,', SigmaO = ',f12.3)")sigmaB, sigmaO

write(KOUT,"(' Upper limit for accepted rel. humidity (%) : ',&
     &'RH2M_MAX=',f12.3)") RH2M_MAX

write(KOUT,"(' Maximum number of Cressman-scans : nmaxscan=',i5)") nmaxscan
write(KOUT,"(' Scan radiuses (in meters) : SCAN_RAD_2M=',&
     &10f12.3)") SCAN_RAD_2M
write(KOUT,"(' Max. height difference betwen model orog.',&
     &' & station altitude (in meters) : RMXHSG=',f12.3)")&
     &RMXHSG

END SUBROUTINE print_nml


