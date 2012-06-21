SUBROUTINE HINTH(KDLEN,KLEN,KDBDY,KMXBDY,KCMBDY,KOBSTYPE,KCURPO,&
                &PAPHIL5,PINTHUV,KVNMRQ)

!**** *HINTH* - Find interpolation heights

!     E. ANDERSSON            ECMWF          01/04/99

!     PURPOSE
!     -------

!     Find out height to interpolate surface winds to.

!**   INTERFACE
!     ---------
!     *CALL* *HINTH(KDLEN,KLEN,KDBDY,KCMBDY,KOBSTYPE,KCURPO,&
!                  &PAPHIL5,PINTHUV,KVNMRQ)
!     WHERE KDLEN   = First dimension, observations
!           KLEN    = Actual number of observations
!           KDBDY   = Second dimension, data
!           KMXBDY  = Maximum number of data
!           KCMBDY  = Number of data in each report
!           KOBSTYPE= Observation type
!           KCURPO  = Pointer to start (in ROBSAR) of each report
!           PAPHIL5 = Height of lowest model level
!           PINTHUV = Interpolation height (m2/s2)
!           KVNMRQ  = Variable number from NVNUMB table

!        HINTH is called from HOP/TL/AD

!**   METHOD
!     ------
!**   EXTERNALS
!     ---------

!**   MODIFICATIONS
!     -------------
!     Erik Andersson  01/04/99 : Original
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCOSJO , ONLY : NVAR
USE YOMCMHDR , ONLY : NCMHFLN  ,NCMHOANS ,&
           &NCMHOAND ,NCMHOANT ,NCMHOANP ,NCMHOBAS ,&
           &NCMHOBAD ,NCMHOBAT ,NCMHOBAP
USE YOMCOCTP , ONLY : NSYNOP   ,NDRIBU   ,NTEMP    ,NPILOT
USE YOMOBS   , ONLY : LUPASHSW ,LMONSWIN ,LSTNSWIN ,LCONSWIN
USE YOMCST   , ONLY : RG
USE YOMOBA   , ONLY : ROBSAR
USE YOMANCS  , ONLY : RMDI
USE YOMVNMB  , ONLY : NVNUMB
USE YOMCT0B  , ONLY : LECMWF

IMPLICIT NONE

INTEGER_M, INTENT(IN) :: KDLEN,KLEN,KDBDY,KMXBDY,KOBSTYPE
INTEGER_M, DIMENSION(KDLEN), INTENT(IN) :: KCURPO,KCMBDY
REAL_B, INTENT(OUT) :: PINTHUV(KDLEN)
REAL_B, INTENT(IN)  :: PAPHIL5(KDLEN)
INTEGER_M, INTENT(INOUT)  :: KVNMRQ(KDLEN,KDBDY)

INTEGER_M :: ICMHFLN
INTEGER_M :: JBDY,JOBS
REAL_B :: ZANMH

#include "fcobs.h"
!     ------------------------------------------------------------------
!*    1.       Use anemometer height of CMA to determine interpolation height
!              -------------------------------------------------------------

IF( .NOT.LECMWF) THEN
  DO JOBS=1,KLEN
    PINTHUV(JOBS) = 10._JPRB*RG
  ENDDO
  RETURN
ENDIF

DO JOBS=1,KLEN
  ICMHFLN = INTREA(ROBSAR(KCURPO(JOBS)+NCMHFLN))
  PINTHUV(JOBS) = 10._JPRB*RG

  IF(KOBSTYPE == NSYNOP)      THEN
    ZANMH = ROBSAR(KCURPO(JOBS)+ICMHFLN+NCMHOANS)
    IF(ZANMH /= RMDI) PINTHUV(JOBS) = ZANMH*RG
!   ZBARH = ROBSAR(KCURPO(JOBS)+ICMHFLN+NCMHOBAS)
  ELSEIF(KOBSTYPE == NDRIBU)      THEN
    ZANMH = ROBSAR(KCURPO(JOBS)+ICMHFLN+NCMHOAND)
    IF(ZANMH /= RMDI) PINTHUV(JOBS) = ZANMH*RG
!   ZBARH = ROBSAR(KCURPO(JOBS)+ICMHFLN+NCMHOBAD)
  ELSEIF(KOBSTYPE == NTEMP )      THEN
    ZANMH = ROBSAR(KCURPO(JOBS)+ICMHFLN+NCMHOANT)
    IF(LUPASHSW) THEN
      IF(ZANMH /= RMDI) PINTHUV(JOBS) = ZANMH*RG
    ENDIF
!   ZBARH = ROBSAR(KCURPO(JOBS)+ICMHFLN+NCMHOBAT)
  ELSEIF(KOBSTYPE == NPILOT)      THEN
    ZANMH = ROBSAR(KCURPO(JOBS)+ICMHFLN+NCMHOANP)
    IF(LUPASHSW) THEN
      IF(ZANMH /= RMDI) PINTHUV(JOBS) = ZANMH*RG
    ENDIF
!   ZBARH = ROBSAR(KCURPO(JOBS)+ICMHFLN+NCMHOBAP)
  ENDIF

ENDDO

!*          2.1   Adjust the list of VNM-requests, according to ship height.
!                 The idea is to use U-operator within model domain and
!                 U10-operator within the model's surface layer
IF(LCONSWIN) THEN
  DO JBDY=1,KMXBDY
    DO JOBS = 1,KLEN
      IF(JBDY > KCMBDY(JOBS)) CYCLE
      IF(PINTHUV(JOBS) > PAPHIL5(JOBS)) THEN
        IF(KVNMRQ(JOBS,JBDY) == NVNUMB(56)) KVNMRQ(JOBS,JBDY)=NVNUMB(01)
        IF(KVNMRQ(JOBS,JBDY) == NVNUMB(57)) KVNMRQ(JOBS,JBDY)=NVNUMB(02)
      ENDIF
    ENDDO
  ENDDO

!*          2.2   Always use U-operator regardless of station height.
ELSEIF(LSTNSWIN) THEN
  WHERE(KVNMRQ(1:KLEN,1:KMXBDY) == NVNUMB(56))&
       &KVNMRQ(1:KLEN,1:KMXBDY)=NVNUMB(01)
  WHERE(KVNMRQ(1:KLEN,1:KMXBDY) == NVNUMB(57))&
       &KVNMRQ(1:KLEN,1:KMXBDY)=NVNUMB(02)

!*          2.3   Always use U10-operator regardless of station height.
ELSEIF(LMONSWIN) THEN
  ! Do nothing. Leave U10/V10 as they are.
ENDIF


RETURN
END SUBROUTINE HINTH
