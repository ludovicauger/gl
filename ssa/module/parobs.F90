MODULE PAROBS


#include "tsmbkind.h"

IMPLICIT NONE


#ifdef CRAY
INTEGER_M, parameter :: JP_intlen = 8
INTEGER_M, parameter :: JP_loglen = 8
#else
INTEGER_M, parameter :: JP_intlen = 4
INTEGER_M, parameter :: JP_loglen = 4
#endif
INTEGER_M, parameter :: JP_realen = 8

INTEGER_M,parameter:: INVALID_REFCOORD=999936000
INTEGER_M, PARAMETER :: JPRAW_MAXSIZE=18
INTEGER_M, PARAMETER :: jpraw_robhdr=JPRAW_MAXSIZE-1
INTEGER_M, PARAMETER :: jpraw_robody=JPRAW_MAXSIZE
INTEGER_M, PARAMETER :: jpraw_statid=1
INTEGER_M, PARAMETER :: jpraw_refcoord=2
INTEGER_M, PARAMETER :: jpraw_reftime=3
INTEGER_M, PARAMETER :: jpraw_obstime=4
INTEGER_M, PARAMETER :: jpraw_lat=5
INTEGER_M, PARAMETER :: jpraw_lon=6
INTEGER_M, PARAMETER :: jpraw_alt=7
INTEGER_M, PARAMETER :: jpraw_rdbflags=8
INTEGER_M, PARAMETER :: jpraw_var_no=9
INTEGER_M, PARAMETER :: jpraw_var1=10
INTEGER_M, PARAMETER :: jpraw_var2=11
INTEGER_M, PARAMETER :: jpraw_departure=12
INTEGER_M, PARAMETER :: jpraw_output_flags=13
INTEGER_M, PARAMETER :: jpraw_modor=14
INTEGER_M, PARAMETER :: jpraw_an_depar=15
INTEGER_M, PARAMETER :: jpraw_fguess=16
INTEGER_M, PARAMETER :: jpraw_var3=jpraw_departure
INTEGER_M, PARAMETER :: jpraw_var4=jpraw_modor
INTEGER_M, PARAMETER :: jpraw_var5=jpraw_an_depar
INTEGER_M, PARAMETER :: jpraw_var6=jpraw_fguess

character(len=*), parameter :: CPraw_output_fmt_head =&
     &'(2x,a8,1x,a15  ,1x,a5,1x,a15  ,2(1x,a7  )'//&
!----------  STATID REFCOORD -TIME    DATE  (LAT,LON)
     &',1x,a9  ,1x,a8  ,1x,a3,1x,a2,1x,a3,1x,a10  ,1x,a10  '//&
!------------  ALTIT   FLAGS VARNO OTYPES VARVALUE 2VARVALUE
     &',1x,a10  ,1x,a10   ,3x,a15,3(1x,a10))'
!---------- DEPARTURE  OUTFLAGS CMAPTR    MODOR
character(len=*), parameter :: CPraw_output_fmt =&
     &'("@",1x,a8,1x,f15.2,1x,i5,1x,f15.6,2(1x,f7.2)'//&
!----------  STATID REFCOORD -TIME DAYTIM (LAT,LON)
     &',1x,f9.2,1x,i8.8,1x,i3,1x,i2,1x,i3,1x,f10.3,1x,f10.3'//&
!------------  ALTIT   FLAGS VARNO OTYPES VARVALUE 2VARVALUE
     &',1x,f10.3,1x,i10.10,1x,a1,1x,i11,1x,i3,3(1x,f10.3))'
!---------- DEPARTURE  OUTFLAGS   'R' CMAPTR      MODOR

END MODULE PAROBS
