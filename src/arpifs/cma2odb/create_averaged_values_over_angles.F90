SUBROUTINE create_averaged_values_over_angles
<<<<<<< HEAD:src/odb/cma2odb/create_averaged_values_over_angles.F90
USE PARKIND1  ,ONLY : JPIM, JPRB, JPRD
=======
USE PARKIND1  ,ONLY : JPIM     ,JPRD
>>>>>>> mf-CY46T1_bf.02:src/arpifs/cma2odb/create_averaged_values_over_angles.F90
USE YOMHOOK,   ONLY : LHOOK, DR_HOOK
USE odb_module
USE mpl_module
USE odbutil, ONLY : ODB_tdiff

implicit none

#include "getactivedb.func.h"

#include "setactivedb.intfb.h"

! ODB missing values
integer(kind=jpim), parameter      :: RMDI = -2147483647
integer(kind=jpim), parameter      :: NMDI = 2147483647

INTEGER(KIND=JPIM)                 :: h   ! ODB handle
INTEGER(KIND=JPIM)                 :: info(2)
integer(kind=jpim)                 :: isopendb
integer(kind=jpim)                 :: ios
INTEGER(KIND=JPIM), allocatable    :: mypools(:)

REAL(kind=JPRD), ALLOCATABLE       :: x(:,:)          

integer(kind=jpim), allocatable    :: index_row(:,:)
integer(kind=jpim)                 :: ii_lat=3, ii_lon=4, ii_date=5, ii_time=6
integer(kind=jpim)                 :: ii_obsvalue=7, ii_incidence_angle= 8, ii_nobs_averaged=9, &
                                   &  ii_std_averaged=10, ii_report_status=11, ii_datum_status=12, &
                                   &  ii_rad_acc_pure=13, ii_faradey_rot_angle=14, ii_pixel_rot_angle=15

CHARACTER*100                      :: CRQFILE='smos_obs_defconfig'
INTEGER(KIND=JPIM)                 :: NO_ANGLES
REAL   (KIND=JPRD)                 :: DELTA
INTEGER(KIND=JPIM), DIMENSION(  4) :: POLARISATION
REAL   (KIND=JPRD), DIMENSION(160) :: INCIDENCE_ANGLE
INTEGER(KIND=JPIM)                 :: WATER_FRACTION
INTEGER(KIND=JPIM)                 :: SMOS_IF         ! smos info flag 025174 flag table entry
LOGICAL                            :: LSMOSIDS
INTEGER(KIND=JPIM)                 :: IO_STATUS
INTEGER(KIND=JPIM)                 :: rc
INTEGER(KIND=JPIM)                 :: nmypools, ipoolno, jpool
INTEGER(KIND=JPIM)                 :: nra, ncols
REAL(KIND=JPRD)                    :: old_hdr_min, old_hdr_max, hdr_min,hdr_max
<<<<<<< HEAD:src/odb/cma2odb/create_averaged_values_over_angles.F90
REAL(KIND=JPRB)                    :: old_polarisation
=======
REAL(KIND=JPRD)                    :: old_polarisation
>>>>>>> mf-CY46T1_bf.02:src/arpifs/cma2odb/create_averaged_values_over_angles.F90
INTEGER(KIND=JPIM)                 :: jangle
INTEGER(KIND=JPIM)                 :: nb_averaged
integer(kind=jpim)                 :: jobs, start_jobs
REAL(KIND=JPRD)                    :: lat_ref,lon_ref
integer(kind=jpim)                 :: pred_date, pred_time
REAL(KIND=JPRD)                    :: ref_tdiff=1200       ! expected time difference 
REAL(KIND=JPRD)                    :: tdiff           ! time difference between two rows
<<<<<<< HEAD:src/odb/cma2odb/create_averaged_values_over_angles.F90
REAL(KIND=JPRB)                    :: avg_obsvalue
REAL(KIND=JPRB)                    :: new_obsvalue
REAL(KIND=JPRB)                    :: avg_incidence_angle
REAL(KIND=JPRB)                    :: avg_rad_acc_pure, avg_faradey_rot_angle, avg_pixel_rot_angle
REAL(KIND=JPRB)                    :: variance
=======
REAL(KIND=JPRD)                    :: avg_obsvalue
REAL(KIND=JPRD)                    :: new_obsvalue
REAL(KIND=JPRD)                    :: avg_incidence_angle
REAL(KIND=JPRD)                    :: avg_rad_acc_pure, avg_faradey_rot_angle, avg_pixel_rot_angle
REAL(KIND=JPRD)                    :: variance
>>>>>>> mf-CY46T1_bf.02:src/arpifs/cma2odb/create_averaged_values_over_angles.F90
integer(kind=jpim)                 :: jpol

integer(kind=jpim)                 :: nb_values

REAL(KIND=JPRD)                    :: ZHOOK_HANDLE

NAMELIST/CONFIG_OBS_SMOS/ NO_ANGLES,DELTA,POLARISATION,INCIDENCE_ANGLE,WATER_FRACTION,SMOS_IF,LSMOSIDS

#include "openmp_obs.h"

IF (LHOOK) CALL DR_HOOK('CREATE_AVERAGED_VALUES_OVER_ANGLES',0,ZHOOK_HANDLE)

! -----------------------------------------
! 2.1 read namelist observations for SMOS
! -----------------------------------------

!Initialize variables
POLARISATION(:)=-999
INCIDENCE_ANGLE(:)=-999.

OPEN(40,FILE=trim(CRQFILE),IOSTAT=IO_STATUS,STATUS='OLD')
IF(IO_STATUS /= 0) THEN
  WRITE(0,*) 'OPEN ERROR ',IO_STATUS,' ON FILE ',CRQFILE
  call mpl_abort( "problem to open namelist file "// trim(CRQFILE))
END IF
READ (40,NML=CONFIG_OBS_SMOS)

CLOSE(40)

!*AFwrite(0,*) 'NO_ANGLES = ', NO_ANGLES
!*AFwrite(0,*) 'INCIDENCE_ANGLE = ', INCIDENCE_ANGLE(1:NO_ANGLES)
!*AFwrite(0,*) 'DELTA = ', DELTA

CALL setactivedb('ECMA')
h=getactivedb()

nmypools = ODB_poolinfo(h)
allocate(mypools(nmypools))
nmypools = ODB_poolinfo(h, mypools)

rc = ODB_addview(h,'averaging_smos')

do jpol=1,4
if (polarisation(jpol) < 0) exit

do jangle=1, NO_ANGLES
  do jpool=1,nmypools
    ipoolno = mypools(jpool)
    hdr_min=INCIDENCE_ANGLE(jangle) - DELTA
    old_hdr_min = ODB_setval(h,'$angle_min',hdr_min,viewname='averaging_smos')
    hdr_max=INCIDENCE_ANGLE(jangle) + DELTA
    old_hdr_max = ODB_setval(h,'$angle_max',hdr_max,viewname='averaging_smos')
    old_polarisation = ODB_setval(h,'$polarisation',POLARISATION(jpol),viewname='averaging_smos')
    rc = ODB_select(h,'averaging_smos',nb_values,ncols,nra=nra,poolno=ipoolno)
    if (nb_values <= 0) cycle ! if not it means the pool is empty; we do not need to process it
    ALLOCATE(x(nra,0:ncols))
    rc = ODB_get(h,'averaging_smos',x,nb_values,ncols,poolno=ipoolno)
    if (nb_values > 0) then
      jobs=1
      do while (jobs <= nb_values)
        nb_averaged=0   
        lat_ref=x(jobs,ii_lat)
        lon_ref=x(jobs,ii_lon)
        pred_date=x(jobs,ii_date)
        pred_time=x(jobs,ii_time)
        start_jobs=jobs
        avg_obsvalue=0.0_JPRD
        new_obsvalue=0.0_JPRD
        avg_incidence_angle=0.0_JPRD
        avg_rad_acc_pure=0.0_JPRD
        avg_faradey_rot_angle=0.0_JPRD
        avg_pixel_rot_angle=0.0_JPRD
        do while (jobs <= nb_values)
          tdiff = abs(ODB_tdiff(int(x(jobs,ii_date)),int(x(jobs, ii_time)),int(pred_date), int(pred_time)))
          if (lat_ref /= x(jobs,ii_lat) .or. lon_ref /= x(jobs,ii_lon) .or. tdiff > ref_tdiff) exit
          nb_averaged = nb_averaged + 1
          avg_obsvalue = avg_obsvalue + x(jobs, ii_obsvalue)
          avg_incidence_angle = avg_incidence_angle + x(jobs, ii_incidence_angle)
          avg_rad_acc_pure = avg_rad_acc_pure + x(jobs, ii_rad_acc_pure)
          avg_faradey_rot_angle = avg_faradey_rot_angle + x(jobs, ii_faradey_rot_angle)
          avg_pixel_rot_angle = avg_pixel_rot_angle + x(jobs, ii_pixel_rot_angle)
          new_obsvalue = new_obsvalue + x(jobs, ii_obsvalue)**2
          jobs = jobs + 1
        enddo
        x(start_jobs, ii_nobs_averaged) = nb_averaged
        if (nb_averaged > 1) then
          x(start_jobs, ii_obsvalue) = avg_obsvalue/nb_averaged
          x(start_jobs, ii_incidence_angle) = avg_incidence_angle/nb_averaged
          x(start_jobs, ii_rad_acc_pure) = avg_rad_acc_pure/nb_averaged
          x(start_jobs, ii_faradey_rot_angle) = avg_faradey_rot_angle/nb_averaged
          x(start_jobs, ii_pixel_rot_angle) = avg_pixel_rot_angle/nb_averaged
          x(start_jobs, ii_nobs_averaged) = nb_averaged
          variance = nb_averaged/(nb_averaged-1)*(new_obsvalue/nb_averaged - (avg_obsvalue/nb_averaged)**2)
          x(start_jobs, ii_std_averaged) = sqrt(max(0.0_JPRD,variance))
        endif
      enddo
    endif
    rc = ODB_put(h,'averaging_smos',x,nb_values,ncols,poolno=ipoolno)
    rc = ODB_cancel(h,'averaging_smos',poolno=ipoolno)
    deallocate(x)
  enddo ! jpool
end do 
end do 

if (allocated(mypools)) deallocate(mypools)

IF (LHOOK) CALL DR_HOOK('CREATE_AVERAGED_VALUES_OVER_ANGLES',1,ZHOOK_HANDLE)

end SUBROUTINE create_averaged_values_over_angles
