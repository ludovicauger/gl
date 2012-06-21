      SUBROUTINE SUSTA

!**** *SUSTA*  - Prescribe the STANDARD ATMOSPHERE

!     Purpose.
!     --------
!           Initialize STANDARD ATMOSPHERE
!        and reference atmosphere for Post-Processing.

!**   Interface.
!     ----------
!        *CALL* *SUSTA

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        Common YOMSTA

!     Method.
!     -------
!        See documentation

!     Externals.  GPPRE  - COMPUTE PRESSURE AT MODEL LEVELS
!     ----------  PPSTA  - TEMP. AND GEOPOTENTIAL OF THE STANDARD ATM.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!     Standard atmosphere definition taken from:
!     Triplet & Roche, Meteorologie generale.
!     U.S. Standard Atmosphere (1976),
!     and S.B. Fels, JAS, 1986, 43, 2, 219-221.

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-10-15
!        Modified 91-06-10 by A.Lasserre-Bigorry (middle atmosphere model)
!                   (Standard atmosphere above 32 Km and under 100 Km)
!        Modified 92-03-30 E.Andersson. Use GPPRE and PPSTA
!        Modified 92-05-05 E.Andersson. Ref. Atm for Post-Processing
!        Modified 93-09-24 E.Andersson. ECMWF St.Atm has no mesosphere.
!        Modified 98-12-07 R. El Khatib 
!     ------------------------------------------------------------------

      USE YOMCST   , ONLY : RG       ,RD
      USE YOMCT0   , ONLY : NPRINTLEV,LOUTPUT
      USE YOMDIM   , ONLY : NFLEVG
      USE YOMGEM   , ONLY : VBH      ,VAH      ,VP00
      USE YOMLUN   , ONLY : NULOUT   ,NULNAM
      USE YOMSTA   , ONLY : STPRE    ,STPHI    ,STTEM    ,STDEN    ,
     &            STZ      ,RZTROP   ,RZSTRA   ,RZSTR2   ,RZSTPO   ,
     &            RZMESO   ,RZMES2   ,RZMEPO   ,RZABOV   ,RTSUR    ,
     &            RTTROP   ,RTSTRA   ,RTSTR2   ,RTSTPO   ,RTMESO   ,
     &            RTMES2   ,RTMEPO   ,RTABOV   ,RPTROP   ,RPSTRA   ,
     &            RPSTR2   ,RPSTPO   ,RPMESO   ,RPMES2   ,RPMEPO   ,
     &            RPABOV   ,RDTDZ1   ,RDTDZ2   ,RDTDZ3   ,RDTDZ4   ,
     &            RDTDZ5   ,RDTDZ6   ,RDTDZ7   ,RDTDZ8   ,RDTDZ9   ,
     &            VZTROP   ,VZSTRA   ,VZSTR2   ,VZSTPO   ,VZMESO   ,
     &            VZMES2   ,VZMEPO   ,VZABOV   ,VTSUR    ,VTTROP   ,
     &            VTSTRA   ,VTSTR2   ,VTSTPO   ,VTMESO   ,VTMES2   ,
     &            VTMEPO   ,VTABOV   ,VPTROP   ,VPSTRA   ,VPSTR2   ,
     &            VPSTPO   ,VPMESO   ,VPMES2   ,VPMEPO   ,VPABOV   ,
     &            VDTDZ1   ,VDTDZ2   ,VDTDZ3   ,VDTDZ4   ,VDTDZ5   ,
     &            VDTDZ6   ,VDTDZ7   ,VDTDZ8   ,VDTDZ9   ,NLEXTRAP ,
     &            HEXTRAP
      USE YOMCT0B  , ONLY : LECMWF

      IMPLICIT LOGICAL(L)

#include "namsta.h"
!     ------------------------------------------------------------------
      PARAMETER (JPPRO=9)
      REAL ZZ(JPPRO),ZDTDZ(JPPRO),ZT(JPPRO),ZP(JPPRO)
      REAL ZPRESH(0:NFLEVG),ZPRESF(NFLEVG),ZLNPRESF(NFLEVG)

      REAL ZRFPRE(NFLEVG),ZRFPHI(NFLEVG),ZRFTEM(NFLEVG)
      REAL ZRFDEN(NFLEVG),ZRFZ  (NFLEVG)


!*       1.    Initialize YOMSTA.
!              ------------------

!      ZZ : Altitude du changement de gradient vertical de temperarure
!      ZP : Pression a cette altitude
!      ZT : Temperature a cette meme altitude
!      ZDTDZ : Gradient vertical de temperature au-dessus de cette altitude

!*    1.0 INITIALISATION DE ZZ ET DE ZDTDZ

      ZSUR =0.
      RZTROP=11 000.
      RZSTRA=20 000.
      RZSTR2=32 100.
      RZSTPO=47 400.
      RZMESO=51 400.
      RZMES2=71 700.
      RZMEPO=85 700.
      RZABOV=100 000.

      RDTDZ1=-6.5E-3
      RDTDZ2=0.
      IF(.NOT.LECMWF) THEN
        RDTDZ3=1.E-3
        RDTDZ4=2.75E-3
        RDTDZ5=0.
        RDTDZ6=-2.75E-3
        RDTDZ7=-1.97E-3
        RDTDZ8=0.
        RDTDZ9=0.
      ELSE
        RDTDZ3=0.
        RDTDZ4=0.
        RDTDZ5=0.
        RDTDZ6=0.
        RDTDZ7=0.
        RDTDZ8=0.
        RDTDZ9=0.
      ENDIF

      RTSUR=288.15

      DO JJPR=1,JPPRO
        IF(JJPR.EQ.1) THEN
          ZZ(1)=ZSUR
          ZDTDZ(1)=RDTDZ1
          ZT(1)=RTSUR
          ZP(1)=VP00
        ELSEIF(JJPR.EQ.2) THEN
          ZZ(2)=RZTROP
          ZDTDZ(2)=RDTDZ2
        ELSEIF(JJPR.EQ.3) THEN
          ZZ(3)=RZSTRA
          ZDTDZ(3)=RDTDZ3
        ELSEIF(JJPR.EQ.4) THEN
          ZZ(4)=RZSTR2
          ZDTDZ(4)=RDTDZ4
        ELSEIF(JJPR.EQ.5) THEN
          ZZ(5)=RZSTPO
          ZDTDZ(5)=RDTDZ5
        ELSEIF(JJPR.EQ.6) THEN
          ZZ(6)=RZMESO
          ZDTDZ(6)=RDTDZ6
        ELSEIF(JJPR.EQ.7) THEN
          ZZ(7)=RZMES2
          ZDTDZ(7)=RDTDZ7
        ELSEIF(JJPR.EQ.8) THEN
          ZZ(8)=RZMEPO
          ZDTDZ(8)=RDTDZ8
        ELSEIF(JJPR.EQ.9) THEN
          ZZ(9)=RZABOV
          ZDTDZ(9)=RDTDZ9
        ENDIF
      ENDDO

!*        1.1 Initialisation des ZT et ZP

      DO JJPR=1,JPPRO-1
        ZZDT=ZDTDZ(JJPR)
        ZZDZ=ZZ(JJPR+1)-ZZ(JJPR)
        IF (ZZDT.NE.0.) THEN
          ZT(JJPR+1)=ZT(JJPR)+ZZDT*ZZDZ
          ZP(JJPR+1)=ZP(JJPR)*(1.+ZZDT*ZZDZ/ZT(JJPR))**(-RG/RD/ZZDT)
        ELSE
          ZT(JJPR+1)=ZT(JJPR)
          ZP(JJPR+1)=ZP(JJPR)*EXP( -RG/RD/ZT(JJPR)*ZZDZ )
        ENDIF
      ENDDO

      DO JJPR=2,JPPRO
        IF(JJPR.EQ.2) THEN
          RPTROP=ZP(2)
          RTTROP=ZT(2)
        ELSEIF(JJPR.EQ.3) THEN
          RPSTRA=ZP(3)
          RTSTRA=ZT(3)
        ELSEIF(JJPR.EQ.4) THEN
          RPSTR2=ZP(4)
          RTSTR2=ZT(4)
        ELSEIF(JJPR.EQ.5) THEN
          RPSTPO=ZP(5)
          RTSTPO=ZT(5)
        ELSEIF(JJPR.EQ.6) THEN
          RPMESO=ZP(6)
          RTMESO=ZT(6)
        ELSEIF(JJPR.EQ.7) THEN
          RPMES2=ZP(7)
          RTMES2=ZT(7)
        ELSEIF(JJPR.EQ.8) THEN
          RPMEPO=ZP(8)
          RTMEPO=ZT(8)
        ELSEIF(JJPR.EQ.9) THEN
          RPABOV=ZP(9)
          RTABOV=ZT(9)
        ENDIF
      ENDDO

!*    1.2 Calcul de l'Altitude (STZ), la Temperature (STTEM),
!         le Geopotentiel (STPHI), la Densite (STDEN), et de
!         la Pression (STPRE) aux niveaux du modele.

      ZPRESH(NFLEVG)=VP00
      CALL GPPRE(1,1,1,NFLEVG,VAH,VBH,ZPRESH,ZPRESF)

      DO JLEV=1,NFLEVG
        ZLNPRESF(JLEV)=LOG(ZPRESF(JLEV))
      ENDDO

      CALL PPSTA('ICAO',1,1,1,NFLEVG,1,ZPRESF,ZLNPRESF,STTEM,STPHI)

      DO JLEV=1,NFLEVG
        STZ(JLEV)=STPHI(JLEV)/RG
        STDEN(JLEV)=ZPRESF(JLEV)/RD/STTEM(JLEV)
        STPRE(JLEV)=ZPRESF(JLEV)
      ENDDO

      IF (LOUTPUT.AND.NPRINTLEV.GE.1) THEN
        WRITE(UNIT=NULOUT,FMT='('' STANDARD ATMOSPHERE'')')
        WRITE(UNIT=NULOUT,FMT='(1X,''JLEV'',1X,
     &    5X,''  PRESSURE          '',
     &    5X,''  TEMPERATURE       '',
     &    5X,''  HEIGHT            '',
     &    5X,''  DENSITY           '')')
        DO JLEV=1,NFLEVG
          WRITE(UNIT=NULOUT,FMT='(1X,I3,2X,4(5X,F20.10))')
     &     JLEV,STPRE(JLEV),STTEM(JLEV),STZ(JLEV),STDEN(JLEV)
        ENDDO
      ENDIF
      
!     ------------------------------------------------------------------
!
!    COMPUTATION OF NLEXTRAP - LEVEL FROM WHERE THE TEMPERATURE 
!                              IS EXTRAPOLATED.
!
      WRITE(NULOUT,*) 'SUSTA - STANDARD ATMOSPHERE HEIGHT'

      IF (LECMWF) THEN
        HEXTRAP=150.
      ELSE
        HEXTRAP=100.
      ENDIF

      CALL POSNAM(NULNAM,'NAMSTA')
      READ(NULNAM,NAMSTA)

      NLEXTRAP=NFLEVG
      ZMIN1=1.E+12
      DO JK=NFLEVG,1,-1

        WRITE(NULOUT,*) JK,STZ(JK)

        ZDZ=ABS(STZ(JK)-HEXTRAP)
        IF(ZDZ.LT.ZMIN1) THEN
          NLEXTRAP=JK
        ENDIF
        ZMIN1=MIN(ZMIN1,ZDZ)
      ENDDO
      
      WRITE(NULOUT,*) 'SUSTA - NLEXTRAP ',NLEXTRAP

!     ------------------------------------------------------------------

!*       2.    REFERENCE FOR POST-PROCESSING
!              -----------------------------


!*       2.1   DEFAULT IS SAME AS ICAO

      DO JJPR=1,JPPRO
        IF(JJPR.EQ.1) THEN
          VTSUR=RTSUR
          VDTDZ1=RDTDZ1
        ELSEIF(JJPR.EQ.2) THEN
          VZTROP=RZTROP
          VTTROP=RTTROP
          VPTROP=RPTROP
          VDTDZ2=RDTDZ2
        ELSEIF(JJPR.EQ.3) THEN
          VZSTRA=RZSTRA
          VTSTRA=RTSTRA
          VPSTRA=RPSTRA
          VDTDZ3=RDTDZ3
        ELSEIF(JJPR.EQ.4) THEN
          VZSTR2=RZSTR2
          VTSTR2=RTSTR2
          VPSTR2=RPSTR2
          VDTDZ4=RDTDZ4
        ELSEIF(JJPR.EQ.5) THEN
          VZSTPO=RZSTPO
          VTSTPO=RTSTPO
          VPSTPO=RPSTPO
          VDTDZ5=RDTDZ5
        ELSEIF(JJPR.EQ.6) THEN
          VZMESO=RZMESO
          VTMESO=RTMESO
          VPMESO=RPMESO
          VDTDZ6=RDTDZ6
        ELSEIF(JJPR.EQ.7) THEN
          VZMES2=RZMES2
          VTMES2=RTMES2
          VPMES2=RPMES2
          VDTDZ7=RDTDZ7
        ELSEIF(JJPR.EQ.8) THEN
          VZMEPO=RZMEPO
          VTMEPO=RTMEPO
          VPMEPO=RPMEPO
          VDTDZ8=RDTDZ8
        ELSEIF(JJPR.EQ.9) THEN
          VZABOV=RZABOV
          VTABOV=RTABOV
          VPABOV=RPABOV
          VDTDZ9=RDTDZ9
        ENDIF
      ENDDO

!*       2.2   FIND OUT FULL LEVEL CLOSEST TO ICAO TROPOPAUSE
!*             IF CLOSEST LEVEL IS MORE THAN ZTHRESH hPa AWAY
!*             DO NOTHING (i.e. USE THE ICAO ATMOSPHERE).

      ZMIN=ABS(STPRE(1)-ZP(2))
      ILEV=1
      DO JLEV=2,NFLEVG
        ZDIFF=ABS(STPRE(JLEV)-ZP(2))
        IF(ZDIFF.LE.ZMIN) THEN
          ZMIN=ZDIFF
          ILEV=JLEV
        ENDIF
      ENDDO

      ZTHRESH=5000.
      IF(ZMIN.GT.ZTHRESH) GOTO 900
      IF (LOUTPUT.AND.NPRINTLEV.GE.1) THEN
        WRITE(NULOUT,*) ' SUSTA: ICAO TROPOPAUSE: ',ZP(2),ZT(2),ZZ(2)
        WRITE(NULOUT,*) ' SUSTA: CLOSEST FULL LEVEL: ',ILEV,STPRE(ILEV)
      ENDIF

!*       2.3   FIND OUT ICAO Z AND T AT NEW PRESSURE

      VPTROP=STPRE(ILEV)
      VZTROP=ZSUR+VTSUR/VDTDZ1
     &      *((VPTROP/VP00)**(-VDTDZ1*RD/RG)-1.)
      VTTROP=VTSUR+VDTDZ1*(VZTROP-ZSUR)
      VDTDZ2=(RTSTRA-VTTROP)/(RZSTRA-VZTROP)

!*        2.4 Initialisation des ZT et ZP

      ZZ(2)=VZTROP
      ZT(2)=VTTROP
      ZP(2)=VPTROP
      ZDTDZ(2)=VDTDZ2
      DO JJPR=2,JPPRO-1
        ZZDT=ZDTDZ(JJPR)
        ZZDZ=ZZ(JJPR+1)-ZZ(JJPR)
        IF (ZZDT.NE.0.) THEN
          ZT(JJPR+1)=ZT(JJPR)+ZZDT*ZZDZ
          ZP(JJPR+1)=ZP(JJPR)*(1.+ZZDT*ZZDZ/ZT(JJPR))**(-RG/RD/ZZDT)
        ELSE
          ZT(JJPR+1)=ZT(JJPR)
          ZP(JJPR+1)=ZP(JJPR)*EXP( -RG/RD/ZT(JJPR)*ZZDZ )
        ENDIF
      ENDDO

      DO JJPR=3,JPPRO
        IF(JJPR.EQ.3) THEN
          VPSTRA=ZP(3)
          VTSTRA=ZT(3)
        ELSEIF(JJPR.EQ.4) THEN
          VPSTR2=ZP(4)
          VTSTR2=ZT(4)
        ELSEIF(JJPR.EQ.5) THEN
          VPSTPO=ZP(5)
          VTSTPO=ZT(5)
        ELSEIF(JJPR.EQ.6) THEN
          VPMESO=ZP(6)
          VTMESO=ZT(6)
        ELSEIF(JJPR.EQ.7) THEN
          VPMES2=ZP(7)
          VTMES2=ZT(7)
        ELSEIF(JJPR.EQ.8) THEN
          VPMEPO=ZP(8)
          VTMEPO=ZT(8)
        ELSEIF(JJPR.EQ.9) THEN
          VPABOV=ZP(9)
          VTABOV=ZT(9)
        ENDIF
      ENDDO

!*        2.5 Print

!     CALL PPSTA('PPREF',1,1,1,NFLEVG,1,ZPRESF,ZLNPRESF,ZRFTEM,ZRFPHI)

!     DO 252 JLEV=1,NFLEVG
!     ZRFZ(JLEV)=ZRFPHI(JLEV)/RG
!     ZRFDEN(JLEV)=ZPRESF(JLEV)/RD/ZRFTEM(JLEV)
!     ZRFPRE(JLEV)=ZPRESF(JLEV)
!252  CONTINUE

!     WRITE(UNIT=NULOUT,FMT='('' PP. REF. ATMOSPHERE'')')
!        WRITE(UNIT=NULOUT,FMT='(1X,''JLEV'',1X,
!    S    5X,''  PRESSURE          '',
!    S    5X,''  TEMPERATURE       '',
!    S    5X,''  HEIGHT            '',
!    S    5X,''  DENSITY           '')')
!     DO 254 JLEV=1,NFLEVG
!     WRITE(UNIT=NULOUT,FMT='(1X,I3,2X,4(5X,F20.10))')
!    S JLEV,ZRFPRE(JLEV),ZRFTEM(JLEV),ZRFZ(JLEV),ZRFDEN(JLEV)
!254  CONTINUE

!     ------------------------------------------------------------------

 900  CONTINUE
      RETURN
      END SUBROUTINE SUSTA
