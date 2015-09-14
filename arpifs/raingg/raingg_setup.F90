SUBROUTINE RAINGG_SETUP(YDDIM)

!**** Set up constants for rain gauge assimilation

!     P. Lopez   ECMWF    August 2012

!     RAINGG_SETUP is called from SUOBS

!     Modifications:
!     --------------
!     F. Vana  28-Nov-2013 : Redesigned trajectory handling
!     K. Yessad (July 2014): Move some variables.
! -------------------------------------------------------------------------

!**** Modules

!* kind     
!O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
USE YOMDIM  , ONLY : TDIM
USE PARKIND1, ONLY : JPIM, JPRB

!* others
USE YOMHOOK , ONLY : LHOOK,   DR_HOOK
USE YOMRAINGG, ONLY : RLIMIT_SD, RR_MIN, REPSLOG,&
                   & NACCLX, KACCL, KACCLT, NACCP, NACCST, NACCEND, NACCTOT,&
                   & KREPTYP, RACCPR3
USE YOMRIP  , ONLY : YRRIP
USE YOMLUN  , ONLY : NULOUT

! -------------------------------------------------------------------------

IMPLICIT NONE      

TYPE(TDIM) , INTENT(INOUT) :: YDDIM
INTEGER (KIND=JPIM) :: IACC, IACCL, IACCP, ITCONV, IWINDOW_4D

REAL (KIND=JPRB) :: ZHOOK_HANDLE

! -------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK ('RAINGG_SETUP',0,ZHOOK_HANDLE)
ASSOCIATE(NPROMA=>YDDIM%NPROMA, NGPBLKS=>YDDIM%NGPBLKS)
! -------------------------------------------------------------------------

!* Set default constants
RLIMIT_SD = 10000.0_JPRB  !  Grid point to obs maximum distance
RR_MIN    = 0.001_JPRB    !  Precipitation minimum threshold for screening
REPSLOG   = 1.0_JPRB      !  Constant offset in precip logarithmic transform
 
WRITE (NULOUT,*) ' RAINGG set-up'
WRITE (NULOUT,*) ' Grid point-Obs. max. dist. [m]     :  ', RLIMIT_SD                   
WRITE (NULOUT,*) ' Precipitation Threshold [mm/h]     :  ', RR_MIN                     
WRITE (NULOUT,*) ' Offset in RR log transform         :  ', REPSLOG                   
  
! Accumulation lengths to be considered (in hours).
KACCL = (/6, 12, 24/)
! Corresponding report types (to be used in SQL requests).
KREPTYP = (/39003, 39004, 39005/)

! Definition of precipitation accumulation periods for each accumulation length.
NACCTOT=0
NACCP(:)=0
! Length of 4D-Var window (in hours)
IWINDOW_4D = YRRIP%NSTOP * INT(YRRIP%TSTEP) / 3600
DO IACCL=1,NACCLX
  IF (KACCL(IACCL) <= IWINDOW_4D) THEN
    NACCP(IACCL) = KACCL(IACCL) * (IWINDOW_4D / KACCL(IACCL) - 1) + 1
    NACCTOT = NACCTOT + NACCP(IACCL)
  ENDIF
ENDDO
WRITE (NULOUT,*) 'Total number of accumulation periods:',NACCTOT
WRITE (NULOUT,*) 'Number of accumulation periods for each accumulation length:'
DO IACCL=1,NACCLX
  WRITE (NULOUT,'(''Accum. length='',i3,''h, NACCP='',i3)') KACCL(IACCL), NACCP(IACCL)
ENDDO

! Determine first and last model time steps and length (in hours) 
! of each rain accumulation period.
ITCONV=INT(3600._JPRB/YRRIP%TSTEP)
IACC=0
WRITE (NULOUT,*) '      iacc    naccst   naccend    kacclt'
IF (NACCTOT > 0) THEN
  ALLOCATE(NACCST (NACCTOT))
  ALLOCATE(NACCEND(NACCTOT))
  ALLOCATE(KACCLT (NACCTOT))
  DO IACCL=1,NACCLX
    DO IACCP=1,NACCP(IACCL)
      IACC = IACC + 1
      NACCST (IACC) = (IACCP-1) * ITCONV
      NACCEND(IACC) = NACCST(IACC) + KACCL(IACCL) * ITCONV - 1
      KACCLT (IACC) = KACCL(IACCL)
      WRITE (NULOUT,'(4(6x,i4))') IACC, NACCST(IACC), NACCEND(IACC), KACCLT(IACC)
    ENDDO
  ENDDO
ENDIF

! Allocate global array for precipitation accumulations in NL 
! and their associated perturbations in TL & AD.
IF (.NOT.ALLOCATED(RACCPR3)) THEN
  ALLOCATE(RACCPR3(NPROMA,NACCTOT,NGPBLKS))
  WRITE (NULOUT,*) 'Allocated array RACCPR3 ',SIZE(RACCPR3),SHAPE(RACCPR3)
  RACCPR3 (:,:,:) = 0.0_JPRB
ENDIF

! -------------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK ('RAINGG_SETUP',1,ZHOOK_HANDLE)
END SUBROUTINE RAINGG_SETUP
