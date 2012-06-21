SUBROUTINE SUEBICU

!**** *SUEBICU* - Initialize Relaxation coefficients
!     Purpose :   For each variable to relaxe, one computes  values
!     -------     of the relaxation coefficients on the whole domain

!** Interface :
!   ----------
!              *CALL* *SUEBICU
!              Explicit arguments :   None
!              -------------------
!              Implicit arguments :
!              -------------------
!              COMMON YEMBICU
!     Method.
!     ------
!     Externals.
!     ---------
!     Reference.
!     ---------
!     Documentation of ARPEGE/ALADIN
!     Author.
!     ------
!        V. Ducrocq  *CNRM/GMAP* METEO-FRANCE

!     Modifications.
!     -------------
!        Original : 92-04-24
!        Modified   92-10-05 by I. Ihasz *MICECO* new coupling method
!        94-01-20 G. Radnoti set EALFA=1 in E-zone after spectral transforms
!        Modified : 96-06-11 L.D. ->AL06
!        01-03-14 M. Szczech : Phasing ->AL15 (no more lmessp)
!        R. El Khatib : 01-08-07 Pruning options
!        02-09-09 C. Moussy : Calculate the derivatives of EALFA, set them to zero when EALFA=1 or EALFA=0
!        R. El Khatib : 03-05-19 B-level distribution + cleaning
!        C. Fischer:03-10-01 set nnal according to width of I zone in order to
!                   allow systematically the convergence of the iterative alpha
!----------------------------------------------------------------------

#include "tsmbkind.h"

USE PERDIM   , ONLY : JPALFNM
USE YOMDIM   , ONLY : NDGLG    ,NDGENL   ,NDLON    ,NDGUNG   ,NDGUXG   , &
          & NDLUNG   ,NDLUXG ,NSPEC2
USE YEMDIM   , ONLY : NBZONG   ,NBZONL   ,NGALEF   ,LECOBI
USE YOMCT0   , ONLY : LNHDYN   ,LOUTPUT  ,NPROC    ,NPRTRV
USE YEMCT0   , ONLY : NBICOU   ,NBICOT   ,NBICOQ   ,NBICOP   ,&
            &NBICPD   ,NBICVD
USE YEMBICU  , ONLY : EALFA    ,REPA     ,NFALFA   ,NEAL     ,NNAL     ,NMAL,&
            &EALFAL  ,EALFAM
USE YOMGEM   , ONLY : NLOEN    ,NSTAGP,  NGPTOT  
USE YOMLUN   , ONLY : NULOUT   ,NULNAM
USE YOMMP    , ONLY : MYSETB   ,NSTA     ,NONL     ,MYLATS   ,NPTRFLOFF, &
          & MYSETV


IMPLICIT NONE

INTERFACE
#include "edir_trans.h"
#include "einv_trans.h" 
END INTERFACE


!* local arrays.

REAL_B :: ZB     (NBZONL+1,NBZONG+1,NGALEF)
REAL_B :: ZEALP  (NGALEF)
REAL_B :: ZEPA   (JPALFNM)
REAL_B :: ZEALFA(NDLON,NGALEF,NDGLG)

REAL_B, ALLOCATABLE :: ZGP(:,:,:), ZSPM(:,:)

INTEGER_M :: IVSETSC(NGALEF), INFD(NPROC) ,IFLDOFF(NPROC)

INTEGER_M :: IA, IENDLON, IGLG, IIA, IJA, IK, IROF, ISTLON, ISUP, JA, JFLD, & 
          & JGL, JIA, JJA, JLON, JL, IFLD, IL, IM, ILF, IBZONGL

!     LOCAL REAL SCALARS
REAL_B :: ZA, ZE, ZEPS, ZO, ZRZONG, ZRZONL, ZT, ZXA, ZYA


#include "nembicu.h"

#include "fctez.h"

IF (LECOBI) THEN

!------------------------------------------------------------------
!*   1. Set default values and modify them.
!       -----------------------------------

  ZEPA(:)=2.16_JPRB
  ZEPA(3)=5.52_JPRB

  CALL POSNAM(NULNAM,'NEMBICU')
  READ(NULNAM,NEMBICU)

  NEAL(1)=2
  NNAL(1)=3
  NMAL(1)=1
  REPA(1)=ZEPA(1)
  NFALFA=1
  ZEPS=1.E-4_JPRB
  ISUP=100
  IBZONGL=MAX(NBZONL,NBZONG)

  IF( NBICOU == 2.OR. NBICOT == 2.OR. NBICOQ == 2.OR.&
   &NBICOP == 2.OR. NBICPD == 2.OR. NBICVD == 2 ) THEN

    IF( NBICOU == 1.OR. NBICOT == 1.OR. NBICOQ == 1.OR.&
     &NBICOP == 1.OR. NBICPD == 1.OR. NBICVD == 1 ) THEN
      JFLD=1
    ELSE
      JFLD=0
    ENDIF

    IF ( NBICOU == 2 ) THEN
      JFLD=JFLD+1
      NEAL(JFLD)=2
      NNAL(JFLD)=3
      NMAL(JFLD)=1
      REPA(JFLD)=ZEPA(1)
      NFALFA(1)=JFLD
    ENDIF

    IF ( NBICOT == 2 ) THEN
      JFLD=JFLD+1
      NEAL(JFLD)=2
      NNAL(JFLD)=3
      NMAL(JFLD)=1
      REPA(JFLD)=ZEPA(2)
      NFALFA(2)=JFLD
    ENDIF

    IF ( NBICOQ == 2 ) THEN
      JFLD=JFLD+1
      NEAL(JFLD)=2
      NNAL(JFLD)=3
      NMAL(JFLD)=1
      REPA(JFLD)=ZEPA(3)
      NFALFA(3)=JFLD
    ENDIF

    IF ( NBICOP == 2 ) THEN
      JFLD=JFLD+1
      NEAL(JFLD)=2
      NNAL(JFLD)=3
      NMAL(JFLD)=1
      REPA(JFLD)=ZEPA(4)
      NFALFA(4)=JFLD
    ENDIF

    IF (LNHDYN) THEN
      IF ( NBICPD == 2 ) THEN
        JFLD=JFLD+1
        NEAL(JFLD)=2
        NNAL(JFLD)=3
        NMAL(JFLD)=1
        REPA(JFLD)=ZEPA(5)
        NFALFA(5)=JFLD
      ENDIF
      IF ( NBICVD == 2 ) THEN
        JFLD=JFLD+1
        NEAL(JFLD)=2
        NNAL(JFLD)=3
        NMAL(JFLD)=1
        REPA(JFLD)=ZEPA(6)
        NFALFA(6)=JFLD
      ENDIF
    ENDIF

  ENDIF

!------------------------------------------------------------------
!*  1.5 Re-set NNAL to ensure convergence
!       -----------------------------------

  IF (IBZONGL>=11 .AND. IBZONGL<=26) THEN
    NNAL(:)=2
    WRITE(NULOUT,*) 'NNAL FORCED TO 2 FOR CONVERGENCE'
  ELSEIF (IBZONGL>=27) THEN
    NNAL(:)=1
    WRITE(NULOUT,*) 'NNAL FORCED TO 1 FOR CONVERGENCE'
  ENDIF

!-------------------------------------------------------------
!*    2. Compute auxilary variables
!        --------------------------

  IF (NBZONL > 0) THEN
    ZRZONL=_ONE_/REAL(NBZONL,JPRB)
  ENDIF
  IF (NBZONG > 0) THEN
    ZRZONG=_ONE_/REAL(NBZONG,JPRB)
  ENDIF
  DO JFLD =1,NGALEF
    ZEALP(JFLD)=&
     &REAL((NMAL(JFLD)+NNAL(JFLD))**(NMAL(JFLD)+NNAL(JFLD)),JPRB)/&
     &REAL((NNAL(JFLD)**NNAL(JFLD))*&
     &(NMAL(JFLD)**NMAL(JFLD))*NEAL(JFLD))
    IF((REPA(JFLD) > -_TWO_).AND.(REPA(JFLD) < _TWO_))THEN
      WRITE(UNIT=NULOUT,FMT='("ERROR REPA CANT BE",F5.2)')REPA(JFLD)
      CALL ABOR1
    ENDIF
  ENDDO

!-------------------------------------------------------------

!*    3.  Initialize the center domain to 0. and the outer domain to 1.
!         -------------------------------------------------------------

  DO JFLD=1,NGALEF
    DO JGL=NDGUNG+NBZONG,NDGUXG-NBZONG
      DO JLON=NDLUNG+NBZONL,NDLUXG-NBZONL
        ZEALFA(JLON,JFLD,JGL)=_ZERO_
      ENDDO
    ENDDO
    DO JGL=1,NDGUNG-1
      DO JLON=1,NDLON
        ZEALFA(JLON,JFLD,JGL)=_ONE_
      ENDDO
    ENDDO
    DO JGL=NDGUXG+1,NDGLG
      DO JLON=1,NDLON
        ZEALFA(JLON,JFLD,JGL)=_ONE_
      ENDDO
    ENDDO
    DO JLON=1,NDLUNG-1
      DO JGL=NDGUNG,NDGUXG
        ZEALFA(JLON,JFLD,JGL)=_ONE_
      ENDDO
    ENDDO
    DO JLON=NDLUXG+1,NDLON
      DO JGL=NDGUNG,NDGUXG
        ZEALFA(JLON,JFLD,JGL)=_ONE_
      ENDDO
    ENDDO
  ENDDO

!--------------------------------------------------------------------

!*     4. Compute in the relaxation area
!         -----------------------------

  IF ((NBZONL > 0).OR.(NBZONG > 0))THEN

!           5.1 Compute ZB


    DO JFLD =1,NGALEF

      IF (NBZONL > 0) THEN
        DO JA=2,NBZONL
          ZA=REAL(JA-1,JPRB)*ZRZONL
          IF(REPA(JFLD) <= -_TWO_) THEN
            ZEPA(JFLD)=-REPA(JFLD)
            ZB(JA,NBZONG+1,JFLD)=FEZBM(ZA,ZEPA(JFLD))
          ELSE
            ZB(JA,NBZONG+1,JFLD)=FEZBP(ZA,REPA(JFLD))
          ENDIF
        ENDDO
      ENDIF

      IF (NBZONG > 0) THEN
        DO JA=2,NBZONG
          ZA=REAL(JA-1,JPRB)*ZRZONG
          IF(REPA(JFLD) <= -_TWO_) THEN
            ZEPA(JFLD)=-REPA(JFLD)
            ZB(NBZONL+1,JA,JFLD)=FEZBM(ZA,ZEPA(JFLD))
          ELSE
            ZB(NBZONL+1,JA,JFLD)=FEZBP(ZA,REPA(JFLD))
          ENDIF
        ENDDO
      ENDIF

      IF ((NBZONL > 0).AND.(NBZONG > 0)) THEN
        DO JIA=2,NBZONL
          ZXA=REAL(JIA-1,JPRB)*ZRZONL
          DO JJA=2,NBZONG
            ZYA=REAL(JJA-1,JPRB)*ZRZONG
            ZA=MAX(ZXA,ZYA)
            ZO=ZA
            IK=0
            513 CONTINUE
            IK=IK+1
            ZE=FEZE(ZA,ZEALP(JFLD),NNAL(JFLD),NMAL(JFLD))
            ZA=(ZXA**ZE+ZYA**ZE)**(_ONE_/ZE)
            ZT=ABS(ZA-ZO)/ZO
            IF (ZT <= ZEPS) GOTO 514
            IF(IK == ISUP) THEN
              WRITE(NULOUT,*) 'NO CONVERGENCE FOR EALFA'
              CALL ABOR1('SUEBICU : NO CONVERGENCE FOR EALFA')
            ENDIF
            ZA=(ZA+ZO)/_TWO_
            ZO=ZA
            GOTO 513
            514 CONTINUE
            IF(REPA(JFLD) <= -_TWO_) THEN
              ZEPA(JFLD)=-REPA(JFLD)
              ZB(JIA,JJA,JFLD)=FEZBM(ZA,ZEPA(JFLD))
            ELSE
              ZB(JIA,JJA,JFLD)=FEZBP(ZA,REPA(JFLD))
            ENDIF
          ENDDO
        ENDDO
      ENDIF

    ENDDO

!          5.2 Initialize EALFA on the relaxation area


    DO JFLD=1,NGALEF

      IF (NBZONG > 0)THEN
        DO JLON=NDLUNG+NBZONL,NDLUXG-NBZONL
          ZEALFA(JLON,JFLD,NDGUNG)=_ONE_
          DO JGL=NDGUNG+1,NDGUNG+NBZONG-1
            IA=NDGUNG+NBZONG+1-JGL
            ZEALFA(JLON,JFLD,JGL)=ZB(NBZONL+1,IA,JFLD)
          ENDDO
          ZEALFA(JLON,JFLD,NDGUXG)=_ONE_
          DO JGL=NDGUXG-NBZONG+1,NDGUXG-1
            IA=JGL-NDGUXG+NBZONG+1
            ZEALFA(JLON,JFLD,JGL)=ZB(NBZONL+1,IA,JFLD)
          ENDDO
        ENDDO
      ENDIF

      IF(NBZONL > 0)THEN
        DO JGL=NDGUNG+NBZONG,NDGUXG-NBZONG
          ZEALFA(NDLUNG,JFLD,JGL)=_ONE_
          DO JLON=NDLUNG+1,NDLUNG+NBZONL-1
            IA=NDLUNG+NBZONL+1-JLON
            ZEALFA(JLON,JFLD,JGL)=ZB(IA,NBZONG+1,JFLD)
          ENDDO
          ZEALFA(NDLUXG,JFLD,JGL)=_ONE_
          DO JLON=NDLUXG-NBZONL+1,NDLUXG-1
            IA=JLON-NDLUXG+NBZONL+1
            ZEALFA(JLON,JFLD,JGL)=ZB(IA,NBZONG+1,JFLD)
          ENDDO
        ENDDO
      ENDIF

      IF((NBZONL > 0).AND.(NBZONG > 0)) THEN
        DO JLON=NDLUNG+1,NDLUNG+NBZONL-1
          IIA=NDLUNG+NBZONL+1-JLON
          DO JGL=NDGUNG+1,NDGUNG+NBZONG-1
            IJA=NDGUNG+NBZONG+1-JGL
            ZEALFA(JLON,JFLD,JGL)=ZB(IIA,IJA,JFLD)
          ENDDO
          DO JGL=NDGUXG-NBZONG+1,NDGUXG-1
            IJA=JGL-NDGUXG+NBZONG+1
            ZEALFA(JLON,JFLD,JGL)=ZB(IIA,IJA,JFLD)
          ENDDO
        ENDDO
        DO JLON=NDLUXG-NBZONL+1,NDLUXG-1
          IIA=JLON-NDLUXG+NBZONL+1
          DO JGL=NDGUNG+1,NDGUNG+NBZONG-1
            IJA=NDGUNG+NBZONG+1-JGL
            ZEALFA(JLON,JFLD,JGL)=ZB(IIA,IJA,JFLD)
          ENDDO
          DO JGL=NDGUXG-NBZONG+1,NDGUXG-1
            IJA=JGL-NDGUXG+NBZONG+1
            ZEALFA(JLON,JFLD,JGL)=ZB(IIA,IJA,JFLD)
          ENDDO
        ENDDO
        DO JLON=NDLUNG,NDLUNG+NBZONL-1
          ZEALFA(JLON,JFLD,NDGUNG)=_ONE_
          ZEALFA(JLON,JFLD,NDGUXG)=_ONE_
        ENDDO
        DO JLON=NDLUXG-NBZONL+1,NDLUXG
          ZEALFA(JLON,JFLD,NDGUNG)=_ONE_
          ZEALFA(JLON,JFLD,NDGUXG)=_ONE_
        ENDDO
        DO JGL=NDGUNG,NDGUNG+NBZONG-1
          ZEALFA(NDLUNG,JFLD,JGL)=_ONE_
          ZEALFA(NDLUXG,JFLD,JGL)=_ONE_
        ENDDO
        DO JGL=NDGUXG-NBZONG+1,NDGUXG
          ZEALFA(NDLUNG,JFLD,JGL)=_ONE_
          ZEALFA(NDLUXG,JFLD,JGL)=_ONE_
        ENDDO
      ENDIF

!*            Feed the extra-longitudes and latitudes
!         -------------------------------------------

      DO JGL=NDGUNG+NBZONG,NDGUXG-NBZONG
        DO JLON=NDLUNG+NBZONL,NDLUXG-NBZONL
          ZEALFA(JLON,JFLD,JGL)=_ZERO_
        ENDDO
      ENDDO

    ENDDO
  ENDIF

!     Redefine EALFA (global to local)

  DO JFLD=1,NGALEF

    IROF=1
    DO JGL=1,NDGENL
      IGLG=MYLATS(JGL)
      ISTLON=NSTA(NPTRFLOFF+JGL,MYSETB)
      IENDLON=NSTA(NPTRFLOFF+JGL,MYSETB)+NONL(NPTRFLOFF+JGL,MYSETB)-1
      DO JLON=ISTLON,IENDLON
        EALFA(IROF,JFLD)=ZEALFA(JLON,JFLD,IGLG)
        IROF=IROF+1
      ENDDO
    ENDDO

  ENDDO   ! JFLD

!   Calculate derivatives of EALFA

  ALLOCATE(ZGP(NGPTOT,NGALEF,1))
  DO JFLD=1,NGALEF
    DO JL=1,NGPTOT
      ZGP(JL,JFLD,1)=EALFA(JL,JFLD)
    ENDDO
  ENDDO
  CALL SUMPIOH(NGALEF,NPROC,NPRTRV,INFD,IFLDOFF)
! Local number of field :
  ILF=INFD(MYSETV)
! Global distribution of fields :
  DO JA=1,NPRTRV
    DO JFLD=1,INFD(JA)
      IVSETSC(IFLDOFF(JA)+JFLD)=JA
    ENDDO
  ENDDO
  ALLOCATE(ZSPM(ILF,NSPEC2))
  CALL EDIR_TRANS(PSPSCALAR=ZSPM,PGP=ZGP,KPROMA=NGPTOT,KVSETSC=IVSETSC)
  DEALLOCATE(ZGP)
! Compute derivatives (distributed)
  IFLD=3*NGALEF
  ALLOCATE(ZGP(NGPTOT,IFLD,1))
  CALL EINV_TRANS(PSPSCALAR=ZSPM,PGP=ZGP,KPROMA=NGPTOT,KVSETSC=IVSETSC, &
   & LDSCDERS=.TRUE.)
  DO JFLD=1,NGALEF
    IL=3*(JFLD-1)+2
    IM=3*(JFLD-1)+3
    DO JL=1,NGPTOT
      EALFAL(JL,JFLD)=ZGP(JL,IL,1)
      EALFAM(JL,JFLD)=ZGP(JL,IM,1)
    ENDDO
  ENDDO

  DO JFLD=1,NGALEF
    DO JL=1,NGPTOT
      IF (EALFA(JL,JFLD) == _ONE_.OR.EALFA(JL,JFLD) == _ZERO_) THEN
        EALFAL(JL,JFLD) = _ZERO_
        EALFAM(JL,JFLD) = _ZERO_
      ELSEIF (EALFA(JL,JFLD) > _ONE_.OR.EALFA(JL,JFLD) < _ZERO_) THEN
        CALL ABOR1('SUEBICU: EALFA IS OUT OF [0,1]')
      ENDIF
    ENDDO
  ENDDO
!

!*   6. Print final Values
!       -------------------

  IF (LOUTPUT) THEN
    DO JFLD=1,NGALEF

      WRITE(UNIT=NULOUT,FMT=' (''JFLD = '',I3)') JFLD
      WRITE(UNIT=NULOUT,FMT=' (''NEAL = '',I3,'' NNAL = '',I3 &
       &,''NMAL = '',I3)') NEAL(JFLD),NNAL(JFLD),NMAL(JFLD)
      WRITE(UNIT=NULOUT,FMT=' (''REPA = '',F5.2)')  REPA(JFLD)
      WRITE(UNIT=NULOUT,FMT=' (''EALFA FOR JFLD=1'')')
      DO JGL=1,NDGENL,100
        IGLG=MYLATS(JGL)
!        WRITE(UNIT=NULOUT,FMT='(''EALFA  ROW = '',I4)') IGLG
        WRITE(UNIT=NULOUT,FMT='(14(1X,E8.2))')&
         &(EALFA(JLON+NSTAGP(JGL),1),JLON=1,NDLON,100)
      ENDDO
    ENDDO
  ENDIF

ENDIF
WRITE(UNIT=NULOUT,FMT='('' END OF SUEBICU !!! '')')

RETURN
END SUBROUTINE SUEBICU
