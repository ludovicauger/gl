      SUBROUTINE SUEBIG(PGM,PGNORX,PGNORY,PGELAM,PGELAT,PRCORI)

!****   SUEBIG : ROUTINE FOR INITIALISATION OF COMMON YOMGC
!       --------

!       PURPOSE  : COMPUTATION OF CORIOLIS PARAMETER, DOUBLY-PERIODICISATION
!       --------   AND FIT OF GEOGRAPHICAL POSITION, DOUBLY-PERIODICISATION
!                  OF GEOGRAPHICAL NORTH UNIT VECTOR AND SET GOMVR.

!**    INTERFACE : CALL SUEBIG
!      ---------

!      EXTERNALS :
!      ----------
!                  ETIBIHI   - FOR DOUBLY-PERIODICISATION
!                  EREESPESM - FOR GO TO SPECRAL SPACE
!                  ESPEREESM - FOR GO TO REAL SPACE

!      EXPLICIT ARGUMENTS :
!      ------------------
!                  NONE.

!      REFERENCES :
!      ----------

!      AUTHOR :
!      ------
!          V. IVANOVICI         09.07.1992

!      MODIFICATION :
!      ------------
!          R. BUBNOVA           13.10.1992: correction of geographical
!                                           position biperiodicisation,
!                                           change of dimensioning.
!          R. BUBNOVA           02.02.1995: cleaning and some corrections
!          Modified  95-06-01 :  F90-LD
!          Modified  96-02-01 : A. Horanyi, reordering of spectral arrays
!          Modified  97-06-20 : P. Le Moigne cleaning + lmessp
!          Modified : 98-07-22 P. Le Moigne (use NDSUR1 for extra longitudes)
!          Modified : 98-11-30 L. Gerard (REFLKUO, REFLCAPE, TEQK, TEQC)
!          Modified : 98-12-10 P. Le Moigne (setup and checkinf of NTRUN)
!      ------------------------------------------------------------------


      USE YOMDIM   , ONLY : NDGL     ,NDGLG    ,NDGSA    ,NDGSAG   ,
     &            NDGEN    ,NDGENG   ,NDGENL   ,NDLON    ,NDLSUR   ,
     &            NDLSM    ,NMSMAX   ,NSMAX    ,NSEFRE   ,NDGUNL   ,
     &            NDGUNG   ,NDGUXG   ,NDLUNG   ,NDLUXG   ,NDSUR1
      USE YOMGEM   , ONLY : RCOLON   ,RSILON   ,NLOEN    ,NSTAGP   ,
     &            NBDYSZG  ,RSTRET   ,REFLCAPE ,REFLKUO  ,TEQC     ,
     &            TEQK  
      USE YEMGEO   , ONLY : EDELX      ,EDELY      ,LBIPX    ,LBIPY
      USE YEMLAP   , ONLY : NESM0G
      USE YOMCST   , ONLY : RPI      ,ROMEGA   ,RA
      USE YOMCT0   , ONLY : NCONF    ,LMESSP   ,LOUTPUT
      USE YOMGC    , ONLY : RCORI    ,GEMU     ,GSQM2    ,GELAM    ,
     &            GELAT    ,GECLO    ,GESLO    ,GM       ,GOMVRL   ,
     &            GOMVRM   ,GNORDL   ,GNORDM
      USE YOMLUN   , ONLY : NULOUT   ,NULNAM
      USE YOMMP    , ONLY : MYSETB   ,NSTA     ,NONL     ,MYLATS   ,
     &            NPTRFLOFF

      IMPLICIT LOGICAL(L)

#include "nemdyn.h"


!     local arrays :
!     ------------
      REAL ZSNM(NSEFRE)
      REAL ZREV(NBDYSZG),  ZR1(0:NDLSM,NDGSA:NDGEN)
      REAL ZR2 (0:NDLSM,NDGSA:NDGEN),  ZR3(0:NDLSM,NDGSA:NDGEN)
      REAL PGM (0:NDLSUR,NDGSAG:NDGENG)
      REAL PGNORX (0:NDLSUR,NDGSAG:NDGENG)
      REAL PGNORY (0:NDLSUR,NDGSAG:NDGENG)
      REAL PGELAM (0:NDLSUR,NDGSAG:NDGENG)
      REAL PGELAT (0:NDLSUR,NDGSAG:NDGENG)
      REAL PRCORI (0:NDLSUR,NDGSAG:NDGENG)
      REAL ZGEMU (0:NDLSM,NDGSAG:NDGENG)
      REAL ZGSQM2 (0:NDLSM,NDGSAG:NDGENG)
      REAL ZGESLO (0:NDLSM,NDGSAG:NDGENG)
      REAL ZGECLO (0:NDLSM,NDGSAG:NDGENG)
      REAL ZGOMVRL(0:NDLSM,NDGSAG:NDGENG)
      REAL ZGOMVRM(0:NDLSM,NDGSAG:NDGENG)

      INTEGER IKNTMP(0:NMSMAX),IKMTMP(0:NSMAX)

!      1.INITIALISATION OF TRUNCATION ORDER FOR MAP FACTOR :
!      ---------------------------------------------------

      ZEPS =1.E-10
      ZEPST=1.E-1

      ISINF=MIN(NSMAX,NMSMAX)
      ISSUP=MAX(NSMAX,NMSMAX)

      NTRUN=INT((1.-ZEPST)*ISINF)
      ITRUN=INT((1.-ZEPST)*ISINF)

      CALL POSNAM(NULNAM,'NEMDYN')
      READ(NULNAM,NEMDYN)

!      2.DOUBLY_PERIODICISATION AND FIT OF GEOGRAPHICAL POSITION :
!      ---------------------------------------------------------


      DO JGL=NDGUNG,NDGUXG
        DO JLON=NDLUNG,NDLUXG
          ZR1(JLON,JGL)=COS(PGELAT(JLON,JGL))*COS(PGELAM(JLON,JGL))
          ZR2(JLON,JGL)=COS(PGELAT(JLON,JGL))*SIN(PGELAM(JLON,JGL))
          ZR3(JLON,JGL)=SIN(PGELAT(JLON,JGL))
        ENDDO
      ENDDO

      CALL ETIBIHI(NDLUNG,NDLON,NDGUNG,NDGLG,1,NDLUXG,NDGUXG,0,NDLSM,
     &             NDGSAG,NDGENG,ZR1,LBIPX,LBIPY,NULOUT)
      CALL ETIBIHI(NDLUNG,NDLON,NDGUNG,NDGLG,1,NDLUXG,NDGUXG,0,NDLSM,
     &             NDGSAG,NDGENG,ZR2,LBIPX,LBIPY,NULOUT)
      CALL ETIBIHI(NDLUNG,NDLON,NDGUNG,NDGLG,1,NDLUXG,NDGUXG,0,NDLSM,
     &             NDGSAG,NDGENG,ZR3,LBIPX,LBIPY,NULOUT)

      DO JGL=NDGUNG,NDGUXG
        DO JLON=NDLUXG+1,NDLON
          ZMAGH= ZR1(JLON,JGL)*ZR1(JLON,JGL)+ZR2(JLON,JGL)*
     &     ZR2(JLON,JGL)
          ZMAG = ZMAGH+ZR3(JLON,JGL)*ZR3(JLON,JGL)
          ZNORMH = SQRT(MAX(1.E-12,ZMAGH))
          ZNORM  = SQRT(MAX(1.E-12,ZMAG ))
          PGELAT(JLON,JGL)=ASIN(MIN(1.,MAX(-1.,ZR3(JLON,JGL)/
     &     ZNORM)))
          ZLAM=ASIN(MIN(1.,MAX(-1.,ZR2(JLON,JGL)/ZNORMH)))
          IF(ZR1(JLON,JGL)/ZNORMH.GE.0) THEN
            PGELAM(JLON,JGL)=ZLAM
          ELSE
            PGELAM(JLON,JGL)=RPI - ZLAM
          ENDIF
        ENDDO
      ENDDO

      DO JGL=NDGUXG+1,NDGLG
        DO JLON=1,NDLON
          ZMAGH= ZR1(JLON,JGL)*ZR1(JLON,JGL)+ZR2(JLON,JGL)*
     &     ZR2(JLON,JGL)
          ZMAG = ZMAGH+ZR3(JLON,JGL)*ZR3(JLON,JGL)
          ZNORMH = SQRT(MAX(1.E-12,ZMAGH))
          ZNORM  = SQRT(MAX(1.E-12,ZMAG ))
          PGELAT(JLON,JGL)=ASIN(MIN(1.,MAX(-1.,ZR3(JLON,JGL)/
     &     ZNORM)))
          ZLAM=ASIN(MIN(1.,MAX(-1.,ZR2(JLON,JGL)/ZNORMH)))
          IF(ZR1(JLON,JGL)/ZNORMH.GE.0) THEN
            PGELAM(JLON,JGL)=ZLAM
          ELSE
            PGELAM(JLON,JGL)=RPI - ZLAM
          ENDIF
        ENDDO
      ENDDO

      IF ((NDLUNG-1).GE.1) CALL ABOR1('NOT YET IMPLEMENTED')

      DO JGL=NDGUNG,NDGUXG
        DO JLON=1,NDLUNG-1
          ZMAGH= ZR1(JLON,JGL)*ZR1(JLON,JGL)+ZR2(JLON,JGL)*
     &     ZR2(JLON,JGL)
          ZMAG = ZMAGH+ZR3(JLON,JGL)*ZR3(JLON,JGL)
          ZNORMH = SQRT(MAX(1.E-12,ZMAGH))
          ZNORM  = SQRT(MAX(1.E-12,ZMAG ))
          PGELAT(JLON,JGL)=ASIN(MIN(1.,MAX(-1.,ZR3(JLON,JGL)/
     &     ZNORM)))
          ZLAM=ASIN(MIN(1.,MAX(-1.,ZR2(JLON,JGL)/ZNORMH)))
          IF(ZR1(JLON,JGL)/ZNORMH.GE.0) THEN
            PGELAM(JLON,JGL)=ZLAM
          ELSE
            PGELAM(JLON,JGL)=RPI - ZLAM
          ENDIF
        ENDDO
      ENDDO

      IF ((NDGUNL-1).GE.1) CALL ABOR1('NOT IMPLEMENTED - ERROR ')

      DO JGL=1,NDGUNG-1
        DO JLON=1    ,NDLON
          IROF=IROF+1
          ZMAGH= ZR1(JLON,JGL)*ZR1(JLON,JGL)+ZR2(JLON,JGL)*
     &     ZR2(JLON,JGL)
          ZMAG = ZMAGH+ZR3(JLON,JGL)*ZR3(JLON,JGL)
          ZNORMH = SQRT(MAX(1.E-12,ZMAGH))
          ZNORM  = SQRT(MAX(1.E-12,ZMAG ))
          PGELAT(JLON,JGL)=ASIN(MIN(1.,MAX(-1.,ZR3(JLON,JGL)/
     &     ZNORM)))
          ZLAM=ASIN(MIN(1.,MAX(-1.,ZR2(JLON,JGL)/ZNORMH)))
          IF(ZR1(JLON,JGL)/ZNORMH.GE.0) THEN
            PGELAM(JLON,JGL)=ZLAM
          ELSE
            PGELAM(JLON,JGL)=RPI - ZLAM
          ENDIF
        ENDDO
      ENDDO

      DO JGL=NDGSAG,NDGENG
        DO JLON=1,NDLON
          ZSINLAT=SIN(PGELAT(JLON,JGL))
          ZGEMU (JLON,JGL)=ZSINLAT
          ZGSQM2(JLON,JGL)=SQRT(MAX(0.,1.-ZSINLAT*ZSINLAT))
          ZGESLO(JLON,JGL)=SIN(PGELAM(JLON,JGL))
          ZGECLO(JLON,JGL)=COS(PGELAM(JLON,JGL))
        ENDDO
      ENDDO


!      3.COMPUTATION AND FIT OF CORIOLIS PARAMETER :
!      ---------------------------------------------



      ZREV(:)=0.
      IROF=1
      DO JGL=NDGSAG,NDGENG
        DO JLON=1,NDLON
          IROF=IROF+1
          ZREV(IROF)=2.*ROMEGA*ZGEMU(JLON,JGL)
        ENDDO
        IROF=IROF+NDSUR1
      ENDDO

!    This is one case where we need to call ESPEREESM and EREESPESM
!    both with LMESSP = false and true.

      IF (NCONF.NE.923.AND.NCONF.NE.926) THEN
        CALL EREESPESM(1,1,ZSNM,ZREV)
        CALL ESPEREESM(1,1,ZSNM,ZREV)
      ENDIF

      IROF=1
      DO JGL=NDGSAG,NDGENG
        DO JLON=1    ,NDLON
          IROF=IROF+1
          PRCORI(JLON,JGL)=ZREV(IROF)
        ENDDO
        IROF=IROF+NDSUR1
      ENDDO

!      4.DOUBLY-PERIODICISATION AND FIT OF MAP FACTOR :
!      ----------------------------------------------


      ZREV(:)=0.
      IROF=1
      DO JGL=NDGUNG,NDGUXG
        DO JLON=NDLUNG,NDLUXG
          IROF=IROF+1+(NDLUNG-1)
          ZREV(IROF)=PGM(JLON,JGL)
        ENDDO
        IROF=IROF+NDSUR1+(NDLON-NDLUXG)
      ENDDO

      CALL ETIBIHI(NDLUNG,NDLON,NDGUNG,NDGLG,1,NDLUXG,NDGUXG,0,NDLSM,
     &             NDGSAG,NDGENG,ZREV,LBIPX,LBIPY,NULOUT)

      IF (NCONF.NE.923.AND.NCONF.NE.926) THEN

!    This is one case where we need to call ESPEREESM and EREESPESM
!    both with LMESSP = false and true.

        CALL EREESPESM(1,1,ZSNM,ZREV)

!*        4.1 Truncation
!         ---------------
        
        IF (NTRUN.GT.ITRUN) THEN
           IF (NTRUN.GT.ISSUP) THEN
              WRITE(NULOUT,*)'NTRUN=',NTRUN,' MAX(NSMAX,NMSMAX)=',ISSUP
              CALL ABOR1(' NTRUN GREATER THAN MAX(NSMAX,NMSMAX) !')
           ELSE
              WRITE(NULOUT,*)'WARNING MAP FACTOR TRUNCATION'
              WRITE(NULOUT,*)'NTRUN > 90% OF MIN(NSMAX,NMSMAX)'
              WRITE(NULOUT,*)'NTRUN=',NTRUN,' MIN(NSMAX,NMSMAX)=',ISINF
           ENDIF
        ENDIF

        NSTM=INT(ZEPS+REAL(NTRUN)*REAL(ISSUP)/REAL(NSMAX))
        NSTN=INT(ZEPS+REAL(NTRUN)*REAL(ISSUP)/REAL(NMSMAX))

        CALL ELLIPS(NSTN,NSTM,IKNTMP,IKMTMP)
        DO JM=0,NSTM
          IKN=4*(IKNTMP(JM)+1)
          DO JJ=NESM0G(JM)+IKN,NESM0G(JM+1)-1
            ZSNM(JJ)=0.0
          ENDDO
        ENDDO
        DO JS = NESM0G(NSTM+1),NSEFRE
          ZSNM(JS)=0.0
        ENDDO

        CALL ESPEREESM(1,1,ZSNM,ZREV)
      ENDIF

      IROF=1
      DO JGL=NDGSAG,NDGENG
        DO JLON=1    ,NDLON
          IROF=IROF+1
          PGM(JLON,JGL)=ZREV(IROF)
        ENDDO
        IROF=IROF+NDSUR1
      ENDDO

!*     4.2 Find maximum, minimum and mean value: setting RSTRET
!      --------------------------------------------------------

      ZGMMAX = PGM(NDLUNG,NDGUNG)
      ZGMMIN = PGM(NDLUNG,NDGUNG)
      ILONX = NDLUNG
      IGLX = NDGUNG
      ILONN = NDLUNG
      IGLN = NDGUNG
      ZGMMOY = 0.
      ZGMST = 0.
      DO  JGL = NDGSAG, NDGENG
        DO  JLON = 1    , NDLON
          IF ( PGM(JLON,JGL).GE.ZGMMAX ) THEN
            ZGMMAX = PGM(JLON,JGL)
            ILONX = JLON
            IGLX = JGL
          ENDIF
          IF ( PGM(JLON,JGL).LE.ZGMMIN ) THEN
            ZGMMIN = PGM(JLON,JGL)
            ILONN = JLON
            IGLN = JGL
          ENDIF
          ZGMMOY = ZGMMOY + PGM(JLON,JGL)*PGM(JLON,JGL)
          ZGMST = ZGMST + PGM(JLON,JGL)
        ENDDO
      ENDDO
      ZGMMOY = ZGMMOY/ZGMST
      RSTRET = ZGMMAX

!*    print values

      IF (LOUTPUT) THEN
        WRITE (NULOUT,*) ' '
        WRITE (NULOUT,*) ' FITTED (REDUCED TRUNCATION) MAP FACTOR '
        WRITE (NULOUT,*) ' NTRUN = ',NTRUN
        WRITE (NULOUT,*) ' '
        WRITE (NULOUT,*) ' GM MAX = ',ZGMMAX,' AT JLON = ',ILONX,
     &   ' JGL = ',IGLX
        WRITE (NULOUT,*) ' GM MIN = ',ZGMMIN,' AT JLON = ',ILONN,
     &   ' JGL = ',IGLN
        WRITE (NULOUT,*) ' GM MOY = ',ZGMMOY
        WRITE (NULOUT,*) ' SUM GM = ',ZGMST
        WRITE (NULOUT,*) ' '
        WRITE (NULOUT,*) ' FINAL RSTRET = ',RSTRET
        WRITE (NULOUT,*) ' '
      ENDIF

!      5.SET THE GEOGRAPHICAL NORTH UNIT VECTOR :
!      ------------------------------------------


      DO JGL=NDGUNG,NDGUXG
        DO JLON=NDLUNG,NDLUXG
          ZR1(JLON,JGL)=PGNORX(JLON,JGL)
          ZR2(JLON,JGL)=PGNORY(JLON,JGL)
        ENDDO
      ENDDO

      CALL ETIBIHI(NDLUNG,NDLON,NDGUNG,NDGLG,1,NDLUXG,NDGUXG,0,NDLSM,
     &             NDGSAG,NDGENG,ZR1,LBIPX,LBIPY,NULOUT)
      CALL ETIBIHI(NDLUNG,NDLON,NDGUNG,NDGLG,1,NDLUXG,NDGUXG,0,NDLSM,
     &             NDGSAG,NDGENG,ZR2,LBIPX,LBIPY,NULOUT)


      DO JGL=NDGUNG,NDGUXG
        DO JLON=NDLUXG+1,NDLON
          ZMAG = ZR1(JLON,JGL)*ZR1(JLON,JGL)+ZR2(JLON,JGL)*ZR2(JLON,JGL)
          ZNORM  = SQRT(MAX(1.E-12,ZMAG ))
          PGNORX(JLON,JGL)=MIN(1.,MAX(-1.,ZR1(JLON,JGL)/ZNORM))
          PGNORY(JLON,JGL)=MIN(1.,MAX(-1.,ZR2(JLON,JGL)/ZNORM))
        ENDDO
      ENDDO

      DO JGL=NDGUXG+1, NDGLG
        DO JLON=1    ,NDLON
          ZMAG = ZR1(JLON,JGL)*ZR1(JLON,JGL)+ZR2(JLON,JGL)*ZR2(JLON,JGL)
          ZNORM  = SQRT(MAX(1.E-12,ZMAG ))
          PGNORX(JLON,JGL)=MIN(1.,MAX(-1.,ZR1(JLON,JGL)/ZNORM))
          PGNORY(JLON,JGL)=MIN(1.,MAX(-1.,ZR2(JLON,JGL)/ZNORM))
        ENDDO
      ENDDO

      DO JGL=NDGUNG,NDGUXG
        DO JLON=1,NDLUNG-1
          ZMAG = ZR1(JLON,JGL)*ZR1(JLON,JGL)+ZR2(JLON,JGL)*ZR2(JLON,JGL)
          ZNORM  = SQRT(MAX(1.E-12,ZMAG ))
          PGNORX(JLON,JGL)=MIN(1.,MAX(-1.,ZR1(JLON,JGL)/ZNORM))
          PGNORY(JLON,JGL)=MIN(1.,MAX(-1.,ZR2(JLON,JGL)/ZNORM))
        ENDDO
      ENDDO

      DO JGL=1,NDGUNG-1
        DO JLON=1    ,NDLON
          ZMAG = ZR1(JLON,JGL)*ZR1(JLON,JGL)+ZR2(JLON,JGL)*ZR2(JLON,JGL)
          ZNORM  = SQRT(MAX(1.E-12,ZMAG ))
          PGNORX(JLON,JGL)=MIN(1.,MAX(-1.,ZR1(JLON,JGL)/ZNORM))
          PGNORY(JLON,JGL)=MIN(1.,MAX(-1.,ZR2(JLON,JGL)/ZNORM))
        ENDDO
      ENDDO

!      6.SET THE VALUES FOR GOMVRL AND GOMVRM :
!      --------------------------------------

      DO JGL=NDGSAG,NDGENG
        DO JLON=1    ,NDLON
          ZXGEO = 2. * ROMEGA * RA * ZGSQM2(JLON,JGL)
          ZGOMVRL(JLON,JGL) =   ZXGEO * PGNORY(JLON,JGL)
          ZGOMVRM(JLON,JGL) = - ZXGEO * PGNORX(JLON,JGL)
        ENDDO
      ENDDO

!      7.INITIALISATION OF BORDERS :
!      ---------------------------

      IF (.NOT.LMESSP) THEN

        DO JGL=NDGSAG,NDGENG
          PGM(0,JGL)=PGM(NLOEN(JGL),JGL)
          PGM(NLOEN(JGL)+1,JGL)=PGM(1,JGL)
          PGM(NLOEN(JGL)+2,JGL)=PGM(2,JGL)
          PGNORX(0,JGL)=PGNORX(NLOEN(JGL),JGL)
          PGNORX(NLOEN(JGL)+1,JGL)=PGNORX(1,JGL)
          PGNORX(NLOEN(JGL)+2,JGL)=PGNORX(2,JGL)
          PGNORY(0,JGL)=PGNORY(NLOEN(JGL),JGL)
          PGNORY(NLOEN(JGL)+1,JGL)=PGNORY(1,JGL)
          PGNORY(NLOEN(JGL)+2,JGL)=PGNORY(2,JGL)
          PGELAM(0,JGL)=PGELAM(NLOEN(JGL),JGL)
          PGELAM(NLOEN(JGL)+1,JGL)=PGELAM(1,JGL)
          PGELAM(NLOEN(JGL)+2,JGL)=PGELAM(2,JGL)
          PGELAT(0,JGL)=PGELAT(NLOEN(JGL),JGL)
          PGELAT(NLOEN(JGL)+1,JGL)=PGELAT(1,JGL)
          PGELAT(NLOEN(JGL)+2,JGL)=PGELAT(2,JGL)
          ZGEMU(0,JGL)=ZGEMU(NLOEN(JGL),JGL)
          ZGEMU(NLOEN(JGL)+1,JGL)=ZGEMU(1,JGL)
          ZGEMU(NLOEN(JGL)+2,JGL)=ZGEMU(2,JGL)
          ZGSQM2(0,JGL)=ZGSQM2(NLOEN(JGL),JGL)
          ZGSQM2(NLOEN(JGL)+1,JGL)=ZGSQM2(1,JGL)
          ZGSQM2(NLOEN(JGL)+2,JGL)=ZGSQM2(2,JGL)
          ZGESLO(0,JGL)=ZGESLO(NLOEN(JGL),JGL)
          ZGESLO(NLOEN(JGL)+1,JGL)=ZGESLO(1,JGL)
          ZGESLO(NLOEN(JGL)+2,JGL)=ZGESLO(2,JGL)
          ZGECLO(0,JGL)=ZGECLO(NLOEN(JGL),JGL)
          ZGECLO(NLOEN(JGL)+1,JGL)=ZGECLO(1,JGL)
          ZGECLO(NLOEN(JGL)+2,JGL)=ZGECLO(2,JGL)
          PRCORI(0,JGL)=PRCORI(NLOEN(JGL),JGL)
          PRCORI(NLOEN(JGL)+1,JGL)=PRCORI(1,JGL)
          PRCORI(NLOEN(JGL)+2,JGL)=PRCORI(2,JGL)
          ZGOMVRL(0,JGL)=ZGOMVRL(NLOEN(JGL),JGL)
          ZGOMVRL(NLOEN(JGL)+1,JGL)=ZGOMVRL(1,JGL)
          ZGOMVRL(NLOEN(JGL)+2,JGL)=ZGOMVRL(2,JGL)
          ZGOMVRM(0,JGL)=ZGOMVRM(NLOEN(JGL),JGL)
          ZGOMVRM(NLOEN(JGL)+1,JGL)=ZGOMVRM(1,JGL)
          ZGOMVRM(NLOEN(JGL)+2,JGL)=ZGOMVRM(2,JGL)
        ENDDO
      ENDIF

!     Redefine GM, GOMVRL, GOMVRM, GELAM, GELAT (global to local)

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
     &     NONL(NPTRFLOFF+JGL,MYSETB)-1
        ELSE
          IGLG=JGL
          IROF=NSTAGP(JGL)
          ISTLON=0
          IENDLON=NDLSM
        ENDIF
        DO JLON=ISTLON,IENDLON
          GM(IROF)=PGM(JLON,IGLG)
          GNORDL(IROF)=PGNORX(JLON,IGLG)
          GNORDM(IROF)=PGNORY(JLON,IGLG)
          GELAM(IROF)=PGELAM(JLON,IGLG)
          GELAT(IROF)=PGELAT(JLON,IGLG)
          GEMU(IROF)=ZGEMU(JLON,IGLG)
          GSQM2(IROF)=ZGSQM2(JLON,IGLG)
          RCOLON(IROF)=COS(PGELAM(JLON,IGLG))
          RSILON(IROF)=SIN(PGELAM(JLON,IGLG))
          GESLO(IROF)=ZGESLO(JLON,IGLG)
          GECLO(IROF)=ZGECLO(JLON,IGLG)
          RCORI(IROF)=PRCORI(JLON,IGLG)
          GOMVRL(IROF)=ZGOMVRL(JLON,IGLG)
          GOMVRM(IROF)=ZGOMVRM(JLON,IGLG)
          IROF=IROF+1
        ENDDO
      ENDDO


! *     8. Set correction factor for tendency of Q used in physics
!         for inhibating convection: TEQK, TEQC
!       -----------------------------------------------------------


      TEQK = REFLKUO / MIN(EDELX, EDELY)
      TEQC = REFLCAPE / MIN(EDELX, EDELY)

!     WARNING: THIS EXPRESSION OF TEQK/C IS INITIALIZED IN THE
!     PRESENT ROUTINE FOR ALADIN AND IN SUGEM1 FOR ARPEGE-IFS.
!     IN CASE OF MODIFICATION YOU HAVE TO CONTROL CONSISTENCY
!     BETWEEN THE TWO EXPRESSIONS.

      IF (LOUTPUT) THEN
        WRITE (NULOUT,*) ' '
        WRITE (NULOUT,*) ' coefficient TEQK = ',TEQK,', TEQC = ',TEQC
        WRITE (NULOUT,*) ' '
      ENDIF

      RETURN
      END SUBROUTINE SUEBIG
