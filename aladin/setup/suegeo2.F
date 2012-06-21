      SUBROUTINE SUEGEO2(PGM,PGNORX,PGNORY,PGELAM,PGELAT,PRCORI)

!**** *SUEGEO2*  - Initialize geometry parameters

!     Purpose.
!     --------
!           Initialize geometry and biperiodicisation keys

!**   Interface.
!     ----------
!        *CALL* *SUEGEO2

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        COMMON YEMGEO

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        EGGX   -  initialize ALADIN geometry

!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation

!     Author.
!     -------
!        Sylvie Malardel and Andras Horanyi *COMPAS/GMAP MICECO*

!     Modifications.
!     --------------
!        Original : 92-02-24

!        Radmila Bubnova 92-07-04: Separation of horizontal and
!                                  vertical parts.
!        Radmila Bubnova 92-09-24: Set up biperiodicisation keys
!        Radmila Bubnova 95-02-03: Some corrections and cleaning
!        Modified  95-06-01 :  F90
!        Radmila Bubnova 96-02-08: New geometrical comdeck yemgsl
!        Modified        96-06-06: L.D. ->AL06
!        Modified        96-11-22: M.E. phasing with cy15t4
!        Modified PLM    96-11-22: phasing with cy16t1
!        Modified : 98-07-22 P. Le Moigne (use NDSUR1 for extra longitudes)
!     ------------------------------------------------------------------


      USE YOMDIM   , ONLY : NDLUNL   ,NDLUXL   ,NDGL     ,NDGLG    ,
     &            NDGNH    ,NDGSA    ,NDGSAG   ,NDGENG   ,NDGENL   ,
     &            NDLON    ,NDLSUR   ,NDLSM    ,NMSMAX   ,NDGUNG   ,
     &            NDGUXG   ,NDLUNG   ,NDLUXG   ,NDSUR1
      USE YEMDIM   , ONLY : NGALEF
      USE YOMGEM   , ONLY : RCOLON   ,RSILON   ,RINDX    ,RINDY    ,
     &            RATATH   ,RATATX   ,NLOEN    ,NMEN     ,NMENG    ,
     &            NDGLU    ,NSTAGP   ,NESTAGP  ,NSTTYP   ,NHTYP    ,
     &            NGPTOT   ,NBDYSZ   ,NBDYSZG  ,NBEEGP   ,NBNEGP   ,
     &            RMUCEN   ,RLOCEN   ,RSTRET   ,TEQREF   ,RNLGINC
      USE YEMGEO   , ONLY : NROTEQ   ,NSOTRP   ,NGIV0    ,ERPK     ,
     &            ELONR    ,ELATR    ,ELON1    ,ELAT1    ,ELON2    ,
     &            ELAT2    ,ELON0    ,ELAT0    ,EDELX    ,EDELY    ,
     &            ELX      ,ELY      ,EXWN     ,EYWN     ,EBETA    ,
     &            LMAP     ,LBIPX    ,LBIPY
      USE YEMGGCM  , ONLY : XGGPK    ,XRPKSM   ,XLAT0R   ,XLON0R   ,
     &            XIPORE   ,XJPORE   ,HSUD     ,XBETA
      USE YEMGSL   , ONLY : RIPORE   ,RJPORE   ,REGPK    ,RNOBILE  ,
     &            RLON0R   ,REBETA   ,RHSUD    ,RMERCAT  ,RESBETA  ,
     &            RECBETA
      USE YEMBICU  , ONLY : EALFA
      USE YOMCT0   , ONLY : LNHDYN   ,LRPLANE  ,LMESSP   ,LOUTPUT
      USE YOMLUN   , ONLY : NULOUT
      USE YOMLEG   , ONLY : RMU      ,RSQM2    ,RLATIG
      USE YOMCST   , ONLY : RPI      ,ROMEGA   ,RA
      USE YOMGC    , ONLY : RCORI    ,GEMU     ,GSQM2    ,GELAM    ,
     &            GELAT    ,GECLO    ,GESLO    ,GM       ,GOMVRL   ,
     &            GOMVRM   ,GNORDL   ,GNORDM   ,OROG     ,OROGL    ,
     &            OROGM    ,OROGLL   ,OROGMM   ,OROGLM   ,GAW
      USE YOMMP    , ONLY : MYSETA   ,MYSETB   ,NPTRLS   ,NSTA     ,
     &            NONL     ,MYLATS   ,NPTRFLOFF

      IMPLICIT LOGICAL (L)

#include "namgem.h"
#include "nemgeo.h"

      INTEGER IDGLU(0:NMSMAX,NDGSA:NDGNH)

      REAL PGELAT(0:NDLSUR,NDGSAG:NDGENG),
     &     PGELAM(0:NDLSUR,NDGSAG:NDGENG)
     &    ,PGNORX(0:NDLSUR,NDGSAG:NDGENG),
     &     PGNORY(0:NDLSUR,NDGSAG:NDGENG)
     &    ,PGM   (0:NDLSUR,NDGSAG:NDGENG)
     &    ,PRCORI(0:NDLSUR,NDGSAG:NDGENG)

      REAL ZGELAT(NGPTOT),ZGELAM(NGPTOT),ZGNORX(NGPTOT),ZGNORY(NGPTOT)
      REAL ZGM(NGPTOT)
!     ------------------------------------------------------------------

!       Initialisation

      PGELAT=0.
      PGELAM=0.
      PGNORX=0.
      PGNORY=0.
      PGM=0.
      PRCORI=0.

!*       2.1  Initialize NLOEN AND NMEN
!             -------------------------


      IF (LMESSP) THEN
        ISTAL=1
        IENDL=NDGENL
      ELSE
        ISTAL=NDGSAG
        IENDL=NDGENG
      ENDIF
      DO JGL=ISTAL,IENDL
        IGLGLO = NPTRLS(MYSETA)+JGL-1
        NLOEN(JGL)=NONL(IGLGLO,MYSETB)
        NMEN (JGL)=NMENG(IGLGLO)
      ENDDO 

!*       2.1    Print NLOEN, NMEN

      IF (LOUTPUT) THEN

        WRITE(UNIT=NULOUT,FMT='(''(JGL,NLOEN,NMEN) '')')
        WRITE(UNIT=NULOUT,FMT='(8(1X,''('',I4,I4,I4,'')''))')
     &   (JGL,NLOEN(JGL),NMEN(JGL),JGL=ISTAL,IENDL)
      ENDIF

!     ------------------------------------------------------------------

!*       3.   Initialize NDGLU
!             ----------------


      DO JGL=NDGSA,NDGNH
        DO JM =NMENG(JGL)+1,NMSMAX
          IDGLU(JM,JGL)=0
        ENDDO
      ENDDO

      DO JGL=NDGSA,NDGNH
        DO JM =0,NMENG(JGL)
          IDGLU(JM,JGL)=1
        ENDDO
      ENDDO

      ISGL=1
      DO JM =0,NMSMAX
        NDGLU(JM)=0
        DO JGL=ISGL,NDGNH
          NDGLU(JM)=NDGLU(JM)+IDGLU(JM,JGL)
        ENDDO
      ENDDO 

      IF (LOUTPUT) THEN
        WRITE(UNIT=NULOUT,FMT='(''(JM,NDGLU) '')')
        WRITE(UNIT=NULOUT,FMT='(8(1X,''('',I4,I4,'')''))')
     &   (JM,NDGLU(JM),JM=0,NMSMAX)
      ENDIF

!     ------------------------------------------------------------------


!    ALLOCATE AND COMPUTE START POSITION OF LATITUDES IN GRID POINT
!    ARRAYS LIKE RATATH

      IF (LMESSP) THEN
        ISTALAT=1
        IENDLAT=NDGENL
      ELSE
        ISTALAT=NDGSAG
        IENDLAT=NDGENG
      ENDIF
      ALLOCATE(NSTAGP(ISTALAT:IENDLAT))
      WRITE(NULOUT,9990) 'NSTAGP   ',SIZE(NSTAGP ),SHAPE(NSTAGP )
      IF (LMESSP) THEN
        ALLOCATE(NESTAGP(ISTALAT:IENDLAT))
        WRITE(NULOUT,9990) 'NESTAGP   ',SIZE(NESTAGP ),SHAPE(NESTAGP )
      ENDIF

      IROF=1
      IEROF=1
      NBNEGP=0
      NBEEGP=0
      IF (LMESSP) THEN
        DO JGL=ISTALAT,IENDLAT
          IGLG=MYLATS(JGL)
          IF (NONL(NPTRFLOFF+JGL,MYSETB).GT.0) THEN
            NSTAGP(JGL)=IROF
            IF (IGLG.LE.NDGUXG) THEN
              IROF=IROF+NDLUXL(NPTRFLOFF+JGL,MYSETB)-
     &                      NDLUNL(NPTRFLOFF+JGL,MYSETB)+1
            ELSE
              IROF=IROF+NONL(NPTRFLOFF+JGL,MYSETB)
              NBNEGP=NBNEGP+NONL(NPTRFLOFF+JGL,MYSETB)
            ENDIF
          ELSE
            NSTAGP(JGL)=0
          ENDIF
        ENDDO
        DO JGL=ISTALAT,IENDLAT
          IGLG=MYLATS(JGL)
          IF (NONL(NPTRFLOFF+JGL,MYSETB).GT.0) THEN
            IF (IGLG.LE.NDGUXG) THEN
              NESTAGP(JGL)=IROF+IEROF-1
              IEROF=IEROF+NDLON-NDLUXG
              NBEEGP=NBEEGP+NDLON-NDLUXG
            ELSE 
              NESTAGP(JGL)=0
            ENDIF
          ELSE
            NESTAGP(JGL)=0
          ENDIF
        ENDDO
      ELSE
        DO JGL=ISTALAT,IENDLAT
          NSTAGP(JGL)=IROF
!JFE      IROF=IROF+NLOENG(JGL)+3
          IROF=IROF+NDLON+NDSUR1
        ENDDO
      ENDIF
      IF (LMESSP) THEN
        NBDYSZ=IROF+IEROF-2
      ELSE
        NBDYSZ=IROF-1
      ENDIF
      NBDYSZG=NDLSUR*NDGLG

      IF (LOUTPUT) THEN
        WRITE(UNIT=NULOUT,FMT='('' NSTAGP'')')
        WRITE(UNIT=NULOUT,FMT='(24(1X,I4))')
     &     (NSTAGP(JGL),JGL=ISTALAT,IENDLAT)
        IF (LMESSP) THEN
          WRITE(UNIT=NULOUT,FMT='('' NESTAGP'')')
          WRITE(UNIT=NULOUT,FMT='(24(1X,I4))')
     &     (NESTAGP(JGL),JGL=ISTALAT,IENDLAT)
        ENDIF
        WRITE(UNIT=NULOUT,FMT='('' NBDYSZ'')')
        WRITE(UNIT=NULOUT,FMT='(1X,I5)') NBDYSZ
        WRITE(UNIT=NULOUT,FMT='('' NBDYSZG'')')
        WRITE(UNIT=NULOUT,FMT='(1X,I5)') NBDYSZG
      ENDIF

!     ------------------------------------------------------------------

!*       4.   Initialize part of YOMGC and YEMGEO for Arpege-Aladin
!             -----------------------------------------------------

!*       4.1.    ALLOCATE ARRAYS
!              ---------------
      ALLOCATE(RCORI  (NBDYSZ))
      WRITE(NULOUT,9990) 'RCORI    ',SIZE(RCORI    ),SHAPE(RCORI    )
      ALLOCATE(GEMU   (NBDYSZ))
      WRITE(NULOUT,9990) 'GEMU     ',SIZE(GEMU     ),SHAPE(GEMU     )
      ALLOCATE(GSQM2  (NBDYSZ))
      WRITE(NULOUT,9990) 'GSQM2    ',SIZE(GSQM2    ),SHAPE(GSQM2    )
      ALLOCATE(GELAM  (NBDYSZ))
      WRITE(NULOUT,9990) 'GELAM    ',SIZE(GELAM    ),SHAPE(GELAM    )
      ALLOCATE(GELAT  (NBDYSZ))
      WRITE(NULOUT,9990) 'GELAT    ',SIZE(GELAT    ),SHAPE(GELAT    )
      ALLOCATE(GECLO  (NBDYSZ))
      WRITE(NULOUT,9990) 'GECLO    ',SIZE(GECLO    ),SHAPE(GECLO    )
      ALLOCATE(GESLO  (NBDYSZ))
      WRITE(NULOUT,9990) 'GESLO    ',SIZE(GESLO    ),SHAPE(GESLO    )
      ALLOCATE(GM     (NBDYSZ))
      WRITE(NULOUT,9990) 'GM       ',SIZE(GM       ),SHAPE(GM       )
      ALLOCATE(GOMVRL (NBDYSZ))
      WRITE(NULOUT,9990) 'GOMVRL   ',SIZE(GOMVRL   ),SHAPE(GOMVRL   )
      ALLOCATE(GOMVRM (NBDYSZ))
      WRITE(NULOUT,9990) 'GOMVRM   ',SIZE(GOMVRM   ),SHAPE(GOMVRM   )
      ALLOCATE(GNORDL (NBDYSZ))
      WRITE(NULOUT,9990) 'GNORDL   ',SIZE(GNORDL   ),SHAPE(GNORDL   )
      ALLOCATE(GNORDM (NBDYSZ))
      WRITE(NULOUT,9990) 'GNORDM   ',SIZE(GNORDM   ),SHAPE(GNORDM   )
      ALLOCATE(GAW (NBDYSZ))
      WRITE(NULOUT,9990) 'GAW   ',SIZE(GAW   ),SHAPE(GAW   )

!*        ALLOCATE SPACE FOR AND INITIALIZE CURVATURE TERMS RATATH, RATATX
!         ----------------------------------------------------------------

      ALLOCATE(RATATH (NBDYSZ))
      WRITE(NULOUT,9990) 'RATATH   ',SIZE(RATATH   ),SHAPE(RATATH   )
      ALLOCATE(RATATX (NBDYSZ))
      WRITE(NULOUT,9990) 'RATATX   ',SIZE(RATATX   ),SHAPE(RATATX   )
      ALLOCATE(RSQM2 (NBDYSZ))
      WRITE(NULOUT,9990) 'RSQM2    ',SIZE(RSQM2    ),SHAPE(RSQM2    )
      ALLOCATE(RCOLON (NBDYSZ))
      WRITE(NULOUT,9990) 'RCOLON   ',SIZE(RCOLON   ),SHAPE(RCOLON   )
      ALLOCATE(RSILON (NBDYSZ))
      WRITE(NULOUT,9990) 'RSILON   ',SIZE(RSILON   ),SHAPE(RSILON   )


      IF (LRPLANE) THEN
        ALLOCATE(RINDX  (NBDYSZ))
        WRITE(NULOUT,9990) 'RINDX    ',SIZE(RINDX    ),SHAPE(RINDX    )
        ALLOCATE(RINDY  (NBDYSZ))
        WRITE(NULOUT,9990) 'RINDY    ',SIZE(RINDY    ),SHAPE(RINDY    )
      ENDIF

      ALLOCATE(OROG   (NBDYSZ))
      WRITE(NULOUT,9990) 'OROG     ',SIZE(OROG     ),SHAPE(OROG     )
      ALLOCATE(OROGL  (NBDYSZ))
      WRITE(NULOUT,9990) 'OROGL    ',SIZE(OROGL    ),SHAPE(OROGL    )
      ALLOCATE(OROGM  (NBDYSZ))
      WRITE(NULOUT,9990) 'OROGM    ',SIZE(OROGM    ),SHAPE(OROGM    )
      IF(LNHDYN) THEN
        ALLOCATE(OROGLL (NBDYSZ))
        WRITE(NULOUT,9990) 'OROGLL   ',SIZE(OROGLL   ),SHAPE(OROGLL   )
        ALLOCATE(OROGMM (NBDYSZ))
        WRITE(NULOUT,9990) 'OROGMM   ',SIZE(OROGMM   ),SHAPE(OROGMM   )
        ALLOCATE(OROGLM (NBDYSZ))
        WRITE(NULOUT,9990) 'OROGLM   ',SIZE(OROGLM   ),SHAPE(OROGLM   )
      ELSE
        ALLOCATE(OROGLL (1))
        ALLOCATE(OROGMM (1))
        ALLOCATE(OROGLM (1))
      ENDIF
      ALLOCATE(EALFA(NBDYSZ+1,NGALEF))
      WRITE(NULOUT,9990) 'EALFA    ',SIZE(EALFA    ),SHAPE(EALFA    )

 9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

      IF (LMESSP) THEN
        ISTLAT=1
        IENDLAT=NDGENL
      ELSE
        ISTLAT=NDGSAG
        IENDLAT=NDGENG
      ENDIF

      IF (LMAP) THEN
        ELATR=ELATR*RPI/180.
        ELONR=ELONR*RPI/180.
        ELAT1=ELAT1*RPI/180.
        ELON1=ELON1*RPI/180.
        ELAT2=ELAT2*RPI/180.
        ELON2=ELON2*RPI/180.
        ELAT0=ELAT0*RPI/180.
        ELON0=ELON0*RPI/180.
        EBETA=EBETA*RPI/180.

        CALL EGGX(RPI,RA,NROTEQ,ELONR,ELATR,EBETA,ELON1,ELAT1
     &   ,ELON2,ELAT2,ELON0,ELAT0,ERPK,NULOUT,NSOTRP,NGIV0
     &   ,PGELAM,PGELAT,PGM,PGNORX,PGNORY,0,NDLSUR
     &   ,NDGSAG,NDGENG,NDLUNG,NDLUXG,NDGUNG,NDGUXG
     &   ,ZDELX,ZDELY)

        IROF=1
        DO JGL =ISTLAT,IENDLAT
          IF (LMESSP) THEN
            IGLG=MYLATS(JGL)
            ISTLON=NSTA(NPTRFLOFF+JGL,MYSETB)
            IENDLON=NSTA(NPTRFLOFF+JGL,MYSETB)+
     &             NONL(NPTRFLOFF+JGL,MYSETB)-1
          ELSE
            IGLG=JGL
            IROF=NSTAGP(JGL)
            ISTLON=0
            IENDLON=NDLSM
          ENDIF

          DO JLON=ISTLON,IENDLON
            GELAT (IROF)=PGELAT    (JLON,IGLG)
            GELAM (IROF)=PGELAM    (JLON,IGLG)
            GNORDL(IROF)=PGNORX    (JLON,IGLG)
            GNORDM(IROF)=PGNORY    (JLON,IGLG)
            GM    (IROF)=PGM       (JLON,IGLG)
            IROF=IROF+1
          ENDDO
        ENDDO

        IF (LMESSP) THEN
          ZGELAT=GELAT
          ZGELAM=GELAM
          ZGNORX=GNORDL
          ZGNORY=GNORDM
          ZGM=GM
        ENDIF

        EDELX=ZDELX
        EDELY=ZDELY

        ELX=REAL(NDLON)*EDELX
        ELY=REAL(NDGLG )*EDELY

        RIPORE = XIPORE
        RJPORE = XJPORE
        REGPK  = XGGPK 
        RNOBILE= XRPKSM**2/RA**2
        RLON0R = XLON0R             
        RHSUD  = HSUD               
        REBETA = XBETA              
        RMERCAT= 1./(RA*COS(XLAT0R))
        RESBETA= SIN(XBETA)         
        RECBETA= COS(XBETA)         

      ELSE

        EDELX=ELX/REAL(NDLON)
        EDELY=ELY/REAL(NDGL )

        DO IROF=1,NBDYSZ
          GELAT (IROF)=RPI/4.
          GELAM (IROF)=0.
          GNORDL(IROF)=0.
          GNORDM(IROF)=1.
          GM    (IROF)=1.
          RCORI (IROF)=2. * ROMEGA * SIN(RPI/4.)
          GEMU  (IROF)=SIN(RPI/4.)
          GSQM2 (IROF)=GEMU(IROF)
          RCOLON(IROF)=1.           
          RSILON(IROF)=0.           
          GESLO (IROF)=0.
          GECLO (IROF)=1.
          GOMVRL(IROF)=2. * ROMEGA * RA * GSQM2(IROF)
          GOMVRM(IROF)=0.
          OROG  (IROF)=0.
          OROGL (IROF)=0.
          OROGM (IROF)=0.
          GAW   (IROF)=0.
          IF(LNHDYN) THEN
            OROGLL(IROF)=0.
            OROGMM(IROF)=0.
            OROGLM(IROF)=0.
          ENDIF
        ENDDO

        IF (.NOT.LMESSP) THEN
          DO JGL=NDGSAG,NDGENG
            IOFF=NSTAGP(JGL)
            RCORI  (0           +IOFF)=RCORI  (NLOEN(JGL)+IOFF)
            RCORI  (NLOEN(JGL)+1+IOFF)=RCORI  (1         +IOFF)
            RCORI  (NLOEN(JGL)+2+IOFF)=RCORI  (2         +IOFF)
            GEMU   (0           +IOFF)=GEMU   (NLOEN(JGL)+IOFF)
            GEMU   (NLOEN(JGL)+1+IOFF)=GEMU   (1         +IOFF)
            GEMU   (NLOEN(JGL)+2+IOFF)=GEMU   (2         +IOFF)
            GSQM2  (0           +IOFF)=GSQM2  (NLOEN(JGL)+IOFF)
            GSQM2  (NLOEN(JGL)+1+IOFF)=GSQM2  (1         +IOFF)
            GSQM2  (NLOEN(JGL)+2+IOFF)=GSQM2  (2         +IOFF)
            GELAM  (0           +IOFF)=GELAM  (NLOEN(JGL)+IOFF)
            GELAM  (NLOEN(JGL)+1+IOFF)=GELAM  (1         +IOFF)
            GELAM  (NLOEN(JGL)+2+IOFF)=GELAM  (2         +IOFF)
            GELAT  (0           +IOFF)=GELAT  (NLOEN(JGL)+IOFF)
            GELAT  (NLOEN(JGL)+1+IOFF)=GELAT  (1         +IOFF)
            GELAT  (NLOEN(JGL)+2+IOFF)=GELAT  (2         +IOFF)
            GECLO  (0           +IOFF)=GECLO  (NLOEN(JGL)+IOFF)
            GECLO  (NLOEN(JGL)+1+IOFF)=GECLO  (1         +IOFF)
            GECLO  (NLOEN(JGL)+2+IOFF)=GECLO  (2         +IOFF)
            GESLO  (0           +IOFF)=GESLO  (NLOEN(JGL)+IOFF)
            GESLO  (NLOEN(JGL)+1+IOFF)=GESLO  (1         +IOFF)
            GESLO  (NLOEN(JGL)+2+IOFF)=GESLO  (2         +IOFF)
            GM     (0           +IOFF)=GM     (NLOEN(JGL)+IOFF)
            GM     (NLOEN(JGL)+1+IOFF)=GM     (1         +IOFF)
            GM     (NLOEN(JGL)+2+IOFF)=GM     (2         +IOFF)
            GOMVRL (0           +IOFF)=GOMVRL (NLOEN(JGL)+IOFF)
            GOMVRL (NLOEN(JGL)+1+IOFF)=GOMVRL (1         +IOFF)
            GOMVRL (NLOEN(JGL)+2+IOFF)=GOMVRL (2         +IOFF)
            GOMVRM (0           +IOFF)=GOMVRM (NLOEN(JGL)+IOFF)
            GOMVRM (NLOEN(JGL)+1+IOFF)=GOMVRM (1         +IOFF)
            GOMVRM (NLOEN(JGL)+2+IOFF)=GOMVRM (2         +IOFF)
            GNORDL (0           +IOFF)=GNORDL (NLOEN(JGL)+IOFF)
            GNORDL (NLOEN(JGL)+1+IOFF)=GNORDL (1         +IOFF)
            GNORDL (NLOEN(JGL)+2+IOFF)=GNORDL (2         +IOFF)
            GNORDM (0           +IOFF)=GNORDM (NLOEN(JGL)+IOFF)
            GNORDM (NLOEN(JGL)+1+IOFF)=GNORDM (1         +IOFF)
            GNORDM (NLOEN(JGL)+2+IOFF)=GNORDM (2         +IOFF)
            OROG (0           +IOFF)=OROG (NLOEN(JGL)+IOFF)
            OROG (NLOEN(JGL)+1+IOFF)=OROG (1         +IOFF)
            OROG (NLOEN(JGL)+2+IOFF)=OROG (2         +IOFF)
            OROGL (0           +IOFF)=OROGL (NLOEN(JGL)+IOFF)
            OROGL (NLOEN(JGL)+1+IOFF)=OROGL (1         +IOFF)
            OROGL (NLOEN(JGL)+2+IOFF)=OROGL (2         +IOFF)
            OROGM (0           +IOFF)=OROGM (NLOEN(JGL)+IOFF)
            OROGM (NLOEN(JGL)+1+IOFF)=OROGM (1         +IOFF)
            OROGM (NLOEN(JGL)+2+IOFF)=OROGM (2         +IOFF)
            GAW (0           +IOFF)=GAW (NLOEN(JGL)+IOFF)
            GAW (NLOEN(JGL)+1+IOFF)=GAW (1         +IOFF)
            GAW (NLOEN(JGL)+2+IOFF)=GAW (2         +IOFF)
          ENDDO
          IF(LNHDYN) THEN
            DO JGL=NDGSAG,NDGENG
              IOFF=NSTAGP(JGL)
              OROGLL (0           +IOFF)=OROGLL (NLOEN(JGL)+IOFF)
              OROGLL (NLOEN(JGL)+1+IOFF)=OROGLL (1         +IOFF)
              OROGLL (NLOEN(JGL)+2+IOFF)=OROGLL (2         +IOFF)
              OROGMM (0           +IOFF)=OROGMM (NLOEN(JGL)+IOFF)
              OROGMM (NLOEN(JGL)+1+IOFF)=OROGMM (1         +IOFF)
              OROGMM (NLOEN(JGL)+2+IOFF)=OROGMM (2         +IOFF)
              OROGLM (0           +IOFF)=OROGLM (NLOEN(JGL)+IOFF)
              OROGLM (NLOEN(JGL)+1+IOFF)=OROGLM (1         +IOFF)
              OROGLM (NLOEN(JGL)+2+IOFF)=OROGLM (2         +IOFF)
            ENDDO
          ENDIF

        ENDIF

        PGM(:,:)=1.
        PGNORX(:,:)=0.
        PGNORY(:,:)=1.
        PGELAT(:,:)=RPI/4.
        PGELAM(:,:)=0.
        PRCORI(:,:)=2. * ROMEGA * SIN(RPI/4.)

      ENDIF

      EXWN=2.*RPI/ELX
      EYWN=2.*RPI/ELY
      IF (LOUTPUT) THEN
        WRITE(NULOUT,'('' ELX   = '',E13.7,'' ELY   = '',E13.7)') ELX,
     &   ELY
        WRITE(NULOUT,'('' EDELX = '',E13.7,'' EDELY = '',E13.7)') EDELX,
     &   EDELY
        WRITE(NULOUT,'('' EXWN  = '',E13.7,'' EYWN  = '',E13.7)') EXWN,
     &   EYWN
        WRITE(NULOUT,'(''     ======================        '')')
        WRITE(NULOUT,'(''   BIPERIODICISATION IN ALADIN:    '')')
        WRITE(NULOUT,'('' LBIPX = '',L2,'' LBIPY = '',L2)') LBIPX,LBIPY
        WRITE(NULOUT,'(''     ======================        '')')
      ENDIF

      IF (LRPLANE) THEN
        IROF=1
        DO JGL =ISTLAT,IENDLAT
          IF (LMESSP) THEN
            IGLG=MYLATS(JGL)
            ISTLON=NSTA(NPTRFLOFF+JGL,MYSETB)
            IENDLON=NSTA(NPTRFLOFF+JGL,MYSETB)+
     &       NONL(NPTRFLOFF+JGL,MYSETB)-1
          ELSE
            IGLG=JGL
            IROF=NSTAGP(JGL)
            ISTLON=0
            IENDLON=NDLSM
          ENDIF
          DO JLON=ISTLON,IENDLON
            RINDX (IROF)=REAL(JLON)
            RINDY (IROF)=REAL(IGLG)
            IROF=IROF+1
          ENDDO
        ENDDO
      ENDIF

!     ---------------------------------------------------------------------

!*       5.    Fail-save variables of YOMLEG
!              -----------------------------

!     Initialisation of RLATIG because we need it in SUGRIB
!     Initialisation of RMU because we need it in SLCSET

      RLATIG(:)=0.
      RMU(:)=0.

      IF (LOUTPUT) THEN
        WRITE(NULOUT,'('' FAILE - SAFE VARIABLES IN ALADIN: '')')
        WRITE(NULOUT,'('' RLATIG= '',E13.7,'' RMU= '',E13.7)')
     &   RLATIG(1), RMU(1)
      ENDIF


!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUEGEO2
