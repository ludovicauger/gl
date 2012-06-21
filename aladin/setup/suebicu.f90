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
!----------------------------------------------------------------------

      USE PERDIM   , ONLY : JPALFNM
      USE YOMDIM   , ONLY : NDGSAG   ,NDGSAL   ,NDGENG   ,NDGENL   ,
     &            NDLON    ,NDLSM    ,NDGUNG   ,NDGUXG   ,NDLUNG   ,
     &            NDLUXG
      USE YEMDIM   , ONLY : NBZONG   ,NBZONL   ,NGALEF   ,LECOBI
      USE YOMCT0   , ONLY : LNHDYN   ,LMESSP   ,LOUTPUT
      USE YEMCT0   , ONLY : NBICOU   ,NBICOT   ,NBICOQ   ,NBICOP   ,
     &            NBICPD   ,NBICVD
      USE YEMBICU  , ONLY : EALFA    ,REPA     ,NFALFA   ,NEAL     ,
     &            NNAL     ,NMAL
      USE YOMGEM   , ONLY : NLOEN    ,NSTAGP
      USE YOMLUN   , ONLY : NULOUT   ,NULNAM
      USE YOMMP    , ONLY : MYSETB   ,NSTA     ,NONL     ,MYLATS   ,
     &            NPTRFLOFF

      IMPLICIT LOGICAL (L)

!* local arrays.

      REAL ZB     (NBZONL+1,NBZONG+1,NGALEF)
      REAL ZEALP  (NGALEF)
      REAL ZEPA   (JPALFNM)
      INTEGER IEAL(JPALFNM),INAL(JPALFNM),IMAL(JPALFNM)
      REAL ZEALFA(0:NDLSM,NGALEF,NDGSAG:NDGENG)

#include "nembicu.h"

#include "fctez.h"

      IF (LECOBI) THEN

!------------------------------------------------------------------
!*   1. Set default values and modify them.
!       -----------------------------------

        IEAL=2
        INAL=1
        IMAL=1
        ZEPA=2.
        ZEALFA=0

        CALL POSNAM(NULNAM,'NEMBICU')
        READ(NULNAM,NEMBICU)

        NEAL(1)=IEAL(1)
        NNAL(1)=INAL(1)
        NMAL(1)=IMAL(1)
        REPA(1)=ZEPA(1)
        NFALFA=1
        ZEPS=1.E-4
        ISUP=100

        IF( NBICOU.EQ.2. OR . NBICOT.EQ.2. OR. NBICOQ.EQ.2 .OR.
     &   NBICOP.EQ.2. OR . NBICPD.EQ.2. OR. NBICVD.EQ.2 ) THEN

          IF( NBICOU.EQ.1. OR . NBICOT.EQ.1. OR. NBICOQ.EQ.1 .OR.
     &     NBICOP.EQ.1. OR . NBICPD.EQ.1. OR. NBICVD.EQ.1 ) THEN
            JFLD=1
          ELSE
            JFLD=0
          ENDIF

          IF ( NBICOU.EQ.2 ) THEN
            JFLD=JFLD+1
            NEAL(JFLD)=IEAL(1)
            NNAL(JFLD)=INAL(1)
            NMAL(JFLD)=IMAL(1)
            REPA(JFLD)=ZEPA(1)
            NFALFA(1)=JFLD
          ENDIF

          IF ( NBICOT.EQ.2 ) THEN
            JFLD=JFLD+1
            NEAL(JFLD)=IEAL(2)
            NNAL(JFLD)=INAL(2)
            NMAL(JFLD)=IMAL(2)
            REPA(JFLD)=ZEPA(2)
            NFALFA(2)=JFLD
          ENDIF

          IF ( NBICOQ.EQ.2 ) THEN
            JFLD=JFLD+1
            NEAL(JFLD)=IEAL(3)
            NNAL(JFLD)=INAL(3)
            NMAL(JFLD)=IMAL(3)
            REPA(JFLD)=ZEPA(3)
            NFALFA(3)=JFLD
          ENDIF

          IF ( NBICOP.EQ.2 ) THEN
            JFLD=JFLD+1
            NEAL(JFLD)=IEAL(4)
            NNAL(JFLD)=INAL(4)
            NMAL(JFLD)=IMAL(4)
            REPA(JFLD)=ZEPA(4)
            NFALFA(4)=JFLD
          ENDIF

          IF (LNHDYN) THEN
            IF ( NBICPD.EQ.2 ) THEN
              JFLD=JFLD+1
              NEAL(JFLD)=IEAL(5)
              NNAL(JFLD)=INAL(5)
              NMAL(JFLD)=IMAL(5)
              REPA(JFLD)=ZEPA(5)
              NFALFA(5)=JFLD
            ENDIF
            IF ( NBICVD.EQ.2 ) THEN
              JFLD=JFLD+1
              NEAL(JFLD)=IEAL(6)
              NNAL(JFLD)=INAL(6)
              NMAL(JFLD)=IMAL(6)
              REPA(JFLD)=ZEPA(6)
              NFALFA(6)=JFLD
            ENDIF
          ENDIF

        ENDIF

!-------------------------------------------------------------
!*    2. Compute auxilary variables
!        --------------------------

        IF (NBZONL.GT.0) THEN
          ZRZONL=1./REAL(NBZONL)
        ENDIF
        IF (NBZONG.GT.0) THEN
          ZRZONG=1./REAL(NBZONG)
        ENDIF
        DO JFLD =1,NGALEF
          ZEALP(JFLD)=
     &     REAL((NMAL(JFLD)+NNAL(JFLD))**(NMAL(JFLD)+NNAL(JFLD)))/
     &     REAL((NNAL(JFLD)**NNAL(JFLD))*
     &     (NMAL(JFLD)**NMAL(JFLD))*NEAL(JFLD))
          IF((REPA(JFLD).GT.-2.).AND.(REPA(JFLD).LT.2.))THEN
            WRITE(UNIT=NULOUT,FMT='("ERROR REPA CANT BE",F5.2)')
     &      REPA(JFLD)
            CALL ABOR1
          ENDIF
        ENDDO

!-------------------------------------------------------------
!*    3.  Initialize the center domain to O. and the outer domain to 1
!         -------------------------------------------------------------
        ZEALFA(NDLUNG+NBZONL:NDLUXG-NBZONL,:,
     &   NDGUNG+NBZONG:NDGUXG-NBZONG)=0.

        ZEALFA(:,:,NDGSAG:NDGUNG-1)=1.
        ZEALFA(:,:,NDGUXG+1:NDGENG)=1.
        ZEALFA(0:NDLUNG-1,:,NDGUNG:NDGUXG)=1.
        ZEALFA(NDLUXG+1:NDLSM,:,NDGUNG:NDGUXG)=1.

!--------------------------------------------------------------------
!*     4. Compute in the relaxation area
!         -----------------------------

        IF ((NBZONL.GT.0).OR.(NBZONG.GT.0))THEN

!           5.1 Compute ZB


          DO JFLD =1,NGALEF

            IF (NBZONL.GT.0) THEN
              DO JA=2,NBZONL
                ZA=REAL(JA-1)*ZRZONL
                IF(REPA(JFLD).LE.-2.) THEN
                  ZEPA(JFLD)=-REPA(JFLD)
                  ZB(JA,NBZONG+1,JFLD)=FEZBM(ZA,ZEPA(JFLD))
                ELSE
                  ZB(JA,NBZONG+1,JFLD)=FEZBP(ZA,REPA(JFLD))
                ENDIF
              ENDDO
            ENDIF

            IF (NBZONG.GT.0) THEN
              DO JA=2,NBZONG
                ZA=REAL(JA-1)*ZRZONG
                IF(REPA(JFLD).LE.-2.) THEN
                  ZEPA(JFLD)=-REPA(JFLD)
                  ZB(NBZONL+1,JA,JFLD)=FEZBM(ZA,ZEPA(JFLD))
                ELSE
                  ZB(NBZONL+1,JA,JFLD)=FEZBP(ZA,REPA(JFLD))
                ENDIF
              ENDDO
            ENDIF

            IF ((NBZONL.GT.0).AND.(NBZONG.GT.0)) THEN
              DO JIA=2,NBZONL
                ZXA=REAL(JIA-1)*ZRZONL
                DO JJA=2,NBZONG
                  ZYA=REAL(JJA-1)*ZRZONG
                  ZA=MAX(ZXA,ZYA)
                  ZO=ZA
                  IK=0
 513              CONTINUE
                  IK=IK+1
                  ZE=FEZE(ZA,ZEALP(JFLD),NNAL(JFLD),NMAL(JFLD))
                  ZA=(ZXA**ZE+ZYA**ZE)**(1./ZE)
                  ZT=ABS(ZA-ZO)/ZO
                  IF (ZT.LE.ZEPS) GOTO 514
                  IF(IK.EQ.ISUP) THEN
                    WRITE(NULOUT,*) 'NO CONVERGENCE FOR EALFA'
                    CALL ABOR1('SUEBIG : NO CONVERGENCE FOR EALFA')
                  ENDIF
                  ZA=(ZA+ZO)/2.
                  ZO=ZA
                  GOTO 513
 514              CONTINUE
                  IF(REPA(JFLD).LE.-2.) THEN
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

            IF (NBZONG.GT.0)THEN
              DO JLON=NDLUNG+NBZONL,NDLUXG-NBZONL
                ZEALFA(JLON,JFLD,NDGUNG)=1.
                DO JGL=NDGUNG+1,NDGUNG+NBZONG-1
                  IA=NDGUNG+NBZONG+1-JGL
                  ZEALFA(JLON,JFLD,JGL)=ZB(NBZONL+1,IA,JFLD)
                ENDDO
                ZEALFA(JLON,JFLD,NDGUXG)=1.
                DO JGL=NDGUXG-NBZONG+1,NDGUXG-1
                  IA=JGL-NDGUXG+NBZONG+1
                  ZEALFA(JLON,JFLD,JGL)=ZB(NBZONL+1,IA,JFLD)
                ENDDO
              ENDDO
            ENDIF

            IF(NBZONL.GT.0)THEN
              DO JGL=NDGUNG+NBZONG,NDGUXG-NBZONG
                ZEALFA(NDLUNG,JFLD,JGL)=1.
                DO JLON=NDLUNG+1,NDLUNG+NBZONL-1
                  IA=NDLUNG+NBZONL+1-JLON
                  ZEALFA(JLON,JFLD,JGL)=ZB(IA,NBZONG+1,JFLD)
                ENDDO
                ZEALFA(NDLUXG,JFLD,JGL)=1.
                DO JLON=NDLUXG-NBZONL+1,NDLUXG-1
                  IA=JLON-NDLUXG+NBZONL+1
                  ZEALFA(JLON,JFLD,JGL)=ZB(IA,NBZONG+1,JFLD)
                ENDDO
              ENDDO
            ENDIF

            IF((NBZONL.GT.0).AND.(NBZONG.GT.0)) THEN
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
                ZEALFA(JLON,JFLD,NDGUNG)=1.
                ZEALFA(JLON,JFLD,NDGUXG)=1.
              ENDDO
              DO JLON=NDLUXG-NBZONL+1,NDLUXG
                ZEALFA(JLON,JFLD,NDGUNG)=1.
                ZEALFA(JLON,JFLD,NDGUXG)=1.
              ENDDO
              DO JGL=NDGUNG,NDGUNG+NBZONG-1
                ZEALFA(NDLUNG,JFLD,JGL)=1.
                ZEALFA(NDLUXG,JFLD,JGL)=1.
              ENDDO
              DO JGL=NDGUXG-NBZONG+1,NDGUXG
                ZEALFA(NDLUNG,JFLD,JGL)=1.
                ZEALFA(NDLUXG,JFLD,JGL)=1.
              ENDDO
            ENDIF

!*            Feed the extra-longitudes and latitudes
!         -------------------------------------------

            IF (.NOT.LMESSP) THEN
              DO JGL = NDGSAG, NDGENG
                ZEALFA(0,JFLD,JGL) = ZEALFA(NLOEN(JGL),JFLD,JGL)
                ZEALFA(NLOEN(JGL)+1,JFLD,JGL) = ZEALFA(1,JFLD,JGL)
                ZEALFA(NLOEN(JGL)+2,JFLD,JGL) = ZEALFA(2,JFLD,JGL)
              ENDDO

            ENDIF

            DO JGL=NDGUNG+NBZONG,NDGUXG-NBZONG
              DO JLON=NDLUNG+NBZONL,NDLUXG-NBZONL
                ZEALFA(JLON,JFLD,JGL)=0.
              ENDDO
            ENDDO

          ENDDO
        ENDIF

!     Redefine EALFA (global to local)

        DO JFLD=1,NGALEF

          IF (LMESSP) THEN
            ISTLAT=1
            IENDLAT=NDGENL
          ELSE
            ISTLAT=NDGSAG
            IENDLAT=NDGENG
          ENDIF

          IROF=1
          DO JGL=ISTLAT,IENDLAT
            IF (LMESSP) THEN
              IGLG=MYLATS(JGL)
              ISTLON=NSTA(NPTRFLOFF+JGL,MYSETB)
              IENDLON=NSTA(NPTRFLOFF+JGL,MYSETB)+
     &         NONL(NPTRFLOFF+JGL,MYSETB)-1
            ELSE
              IGLG=JGL
              IROF=NSTAGP(JGL)
              ISTLON=0
              IENDLON=NDLSM
            ENDIF
            DO JLON=ISTLON,IENDLON
              EALFA(IROF,JFLD)=ZEALFA(JLON,JFLD,IGLG)
              IROF=IROF+1
            ENDDO
          ENDDO

        ENDDO   ! JFLD


!*   6. Print final Values
!       -------------------

        IF (LOUTPUT) THEN
          DO JFLD=1,NGALEF

            WRITE(UNIT=NULOUT,FMT=' (''JFLD = '',I3)') JFLD
            WRITE(UNIT=NULOUT,FMT=' (''NEAL = '',I3,'' NNAL = '',I3
     &       ,''NMAL = '',I3)') NEAL(JFLD),NNAL(JFLD),NMAL(JFLD)
            WRITE(UNIT=NULOUT,FMT=' (''REPA = '',F5.2)')  REPA(JFLD)
            WRITE(UNIT=NULOUT,FMT=' (''EALFA FOR JFLD=1'')')
            DO JGL=NDGSAL,NDGENL,100
              IGLG=MYLATS(JGL)
!        WRITE(UNIT=NULOUT,FMT='(''EALFA  ROW = '',I4)') IGLG
              WRITE(UNIT=NULOUT,FMT='(14(1X,E8.2))') 
     &         (EALFA(JLON+NSTAGP(JGL),1),JLON=1,NDLON,100)
            ENDDO
          ENDDO
        ENDIF

      ENDIF
      WRITE(UNIT=NULOUT,FMT='('' END OF SUEBICU !!! '')')

      RETURN
      END SUBROUTINE SUEBICU
