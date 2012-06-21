SUBROUTINE SUGRIDUG1

!**** *SUGRIDUG1*  - Initialize the upper air grid-point fields using
!                    artificial data

!     Purpose.
!     --------
!           Initialize the upper air gridpoint fields of the model
!           using artificial data

!**   Interface.
!     ----------
!        *CALL* *SUGRIDUG1

!        Explicit arguments :
!        ------------------

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS


!     Author.
!     -------
!        George Mozdzynski *ECMWF*

!     Modifications.
!     --------------
!        Original : 97-09-22 
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!          - removal of LRPOLE in YOMCT0.
!          - removal of LLPOLE and code under LRPOLE, LLPOLE.
!          - removal of argument .FALSE. in 'CALL SPEREE'.
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NFLEVG   ,&
            &NPROMA   ,NFGPUA   ,NSMAX    ,NSPEC2   ,NUMP     ,&
            &LGPUA    ,LGPQ     ,LGPO3    ,LGPL     ,LGPI     ,&
            &LGPA
USE YOMLUN   , ONLY : NULOUT
USE YOMCT3   , ONLY : LGPQINSP
USE YOMGEM   , ONLY : NSTAGP   ,NGPTOT   ,NBDYSZ
USE YOMGPUAB , ONLY : GPUABUF
USE YOMLAP   , ONLY : NASM0    ,MYMS


IMPLICIT NONE




REAL_B,TARGET  :: ZGPUA(NPROMA,NFGPUA)
REAL_B,POINTER :: ZQT0 (:,:)
REAL_B,POINTER :: ZO3T0 (:,:)
REAL_B,POINTER :: ZLT0 (:,:)
REAL_B,POINTER :: ZIT0 (:,:)
REAL_B,POINTER :: ZAT0 (:,:)
REAL_B,ALLOCATABLE :: ZZQT0(:,:)
REAL_B,ALLOCATABLE :: ZZO3T0(:,:)
REAL_B,ALLOCATABLE :: ZZLT0(:,:)
REAL_B,ALLOCATABLE :: ZZIT0(:,:)
REAL_B,ALLOCATABLE :: ZZAT0(:,:)
REAL_B,ALLOCATABLE :: ZSPQ(:)

!     LOCAL INTEGER SCALARS
INTEGER_M :: ICEND, IDUM, IEND, IENDC, IENDROW, &
             &IM, IMAXRECS, IPCT, IPT, IREADS, IROF, ISP, &
             &IST, ISTC, ISTROW, ITASK, J, JGL, JJPCT, &
             &JLEV, JLON, JMLOC, JN, JROF, JSTGLO

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLINIT0
LOGICAL :: LLFILLED

!     LOCAL REAL SCALARS
REAL_B :: ZDUM, ZQMAX, ZQMIN


INTERFACE
#include "sc2rdg.h"
#include "sc2wrg.h"
#include "gpnorm2.h"
END INTERFACE

!     ------------------------------------------------------------------


LLINIT0=.TRUE.
IPT=0
IF( LGPQ )THEN
  ALLOCATE (ZZQT0(NBDYSZ,NFLEVG))
  ALLOCATE (ZSPQ(NSPEC2))
  ZSPQ(:)=_ZERO_
  ZZQT0(:,:)=_ZERO_
  ZQMIN= 0.25E-5_JPRB
  ZQMAX= 0.01_JPRB
  DO JLEV=1,NFLEVG
    DO JMLOC=1,NUMP
      IM = MYMS(JMLOC)
      DO JN=IM,NSMAX
        ISP = NASM0(IM)+(JN-IM)*2
        ZSPQ(ISP)=1.E-09_JPRB * IM * JN * JLEV &
         &/ ( REAL(NSMAX*NSMAX,JPRB) * REAL(NFLEVG,JPRB) )
        IF (IM  /=  0) THEN
          ZSPQ(ISP+1)=_ZERO_
        ENDIF
      ENDDO
    ENDDO
    IF (NUMP > 0.AND. MYMS(1) == 0) THEN
      ZSPQ(NASM0(0))=ZQMIN+ (ZQMAX-ZQMIN)*&
       &MAX(_ZERO_,REAL(2*JLEV,JPRB)/REAL(NFLEVG,JPRB)-_ONE_)
    ENDIF
    CALL SPEREE(1,1,ZSPQ,ZZQT0(1,JLEV))
  ENDDO
  DEALLOCATE(ZSPQ)
  ZQT0 => ZGPUA(1:NPROMA,IPT+1:IPT+NFLEVG)
  IPT  = IPT +NFLEVG
ENDIF
IF( LGPO3 )THEN
  ALLOCATE (ZZO3T0(NBDYSZ,NFLEVG))
  ZZO3T0(:,:)=_ZERO_
  ZO3T0 => ZGPUA(1:NPROMA,IPT+1:IPT+NFLEVG)
  IPT  = IPT +NFLEVG
ENDIF
IF( LGPL )THEN
  ALLOCATE  (ZZLT0(NBDYSZ,NFLEVG))
  ZZLT0(:,:)=_ZERO_
  ZLT0 => ZGPUA(1:NPROMA,IPT+1:IPT+NFLEVG)
  IPT  = IPT +NFLEVG
ENDIF
IF( LGPI )THEN
  ALLOCATE (ZZIT0(NBDYSZ,NFLEVG))
  ZZIT0(:,:)=_ZERO_
  ZIT0 => ZGPUA(1:NPROMA,IPT+1:IPT+NFLEVG)
  IPT  = IPT +NFLEVG
ENDIF
IF( LGPA )THEN
  ALLOCATE (ZZAT0(NBDYSZ,NFLEVG))
  ZZAT0(:,:)=_ZERO_
  ZAT0 => ZGPUA(1:NPROMA,IPT+1:IPT+NFLEVG)
  IPT  = IPT +NFLEVG
ENDIF


!     ------------------------------------------------------------------

!*       ADD TO UPPER AIR GRIDPOINT WORKFILE.
!        ------------------------------------


LLFILLED = GPUABUF%LFILLED
DO JSTGLO=1,NGPTOT,NPROMA
  ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
  IPCT=1
  ISTC=1
  IENDC=ICEND
  IF(LLFILLED) THEN
    CALL SC2RDG(GPUABUF,IPCT,JSTGLO,ISTC,IENDC,ZGPUA)
  ENDIF
  DO JLEV=1,NFLEVG
!OCL NOALIAS
    DO J=ISTC,IENDC
      IF (LLINIT0) THEN
        IF( LGPQ.AND..NOT.LGPQINSP )THEN
          ZQT0(J,JLEV)=_ZERO_
        ENDIF
        IF( LGPO3 )THEN
          ZO3T0(J,JLEV)=_ZERO_
        ENDIF
        IF( LGPL )THEN
          ZLT0(J,JLEV)=_ZERO_
        ENDIF
        IF( LGPI )THEN
          ZIT0(J,JLEV)=_ZERO_
        ENDIF
        IF( LGPA )THEN
          ZAT0(J,JLEV)=_ZERO_
        ENDIF
      ENDIF
      IF( LGPQ )THEN
        ZQT0(J,JLEV)=ZZQT0(JSTGLO+J-1,JLEV)
      ENDIF
      IF( LGPO3 )THEN
        ZO3T0(J,JLEV)=ZZO3T0(JSTGLO+J-1,JLEV)
      ENDIF
      IF( LGPL )THEN
        ZLT0(J,JLEV)=ZZLT0(JSTGLO+J-1,JLEV)
      ENDIF
      IF( LGPI )THEN
        ZIT0(J,JLEV)=ZZIT0(JSTGLO+J-1,JLEV)
      ENDIF
      IF( LGPA )THEN
        ZAT0(J,JLEV)=ZZAT0(JSTGLO+J-1,JLEV)
      ENDIF
    ENDDO
  ENDDO
  CALL SC2WRG(GPUABUF,IPCT,JSTGLO,ISTC,IENDC,ZGPUA)
ENDDO

IF (ALLOCATED(ZZQT0)) DEALLOCATE (ZZQT0)
IF (ALLOCATED(ZZO3T0)) DEALLOCATE (ZZO3T0)
IF (ALLOCATED(ZZLT0)) DEALLOCATE (ZZLT0)
IF (ALLOCATED(ZZIT0)) DEALLOCATE (ZZIT0)
IF (ALLOCATED(ZZAT0)) DEALLOCATE (ZZAT0)

WRITE(NULOUT,'(A,A)') ' SUGRIDUG1 : STATISTICS FOR ALL ','GPUABUF FIELDS'
IPT=1
IF( LGPQ )THEN
  WRITE(NULOUT,'(A)') ' SPECIFIC HUMIDITY '
  CALL GPNORM2 (NFLEVG,IPT,GPUABUF)
  IPT  = IPT +NFLEVG
ENDIF
IF( LGPO3 )THEN
  WRITE(NULOUT,'(A)') ' OZONE '
  CALL GPNORM2 (NFLEVG,IPT,GPUABUF)
  IPT  = IPT +NFLEVG
ENDIF
IF( LGPL )THEN
  WRITE(NULOUT,'(A)') ' LIQUID WATER '
  CALL GPNORM2 (NFLEVG,IPT,GPUABUF)
  IPT  = IPT +NFLEVG
ENDIF
IF( LGPI )THEN
  WRITE(NULOUT,'(A)') ' ICE WATER '
  CALL GPNORM2 (NFLEVG,IPT,GPUABUF)
  IPT  = IPT +NFLEVG
ENDIF
IF( LGPA )THEN
  WRITE(NULOUT,'(A)') ' CLOUD FRACTION '
  CALL GPNORM2 (NFLEVG,IPT,GPUABUF)
  IPT  = IPT +NFLEVG
ENDIF


!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SUGRIDUG1
