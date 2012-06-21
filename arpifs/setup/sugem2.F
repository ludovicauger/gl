      SUBROUTINE SUGEM2


      USE YOMCST   , ONLY : RPI      ,ROMEGA   ,RA
      USE YOMDIM   , ONLY : NDGL     ,NDGLG    ,NDGSAG   ,NDGENG   ,
     &            NDGENL
      USE YOMGEM   , ONLY : RCOLON   ,RSILON   ,RINDX    ,RINDY    ,
     &            NLOENG   ,NSTAGP   ,NSTTYP   ,NBDYSZ   ,RMUCEN   ,
     &            RLOCEN   ,RSTRET   ,RC2P1    ,RC2M1
      USE YOMCT0   , ONLY : NFRCO    ,NPRINTLEV,LRPOLE   ,LNHDYN   ,
     &            LRPLANE  ,LMESSP   ,LOUTPUT  ,LALLOPR
      USE YOMGC    , ONLY : RCORI    ,GEMU     ,GSQM2    ,GELAM    ,
     &            GELAT    ,GECLO    ,GESLO    ,GM       ,GOMVRL   ,
     &            GOMVRM   ,GNORDL   ,GNORDM   ,OROG     ,OROGL    ,
     &            OROGM    ,OROGLL   ,OROGMM   ,OROGLM   ,GAW      ,
     &            NGPLAT
      USE YOMLUN   , ONLY : NULOUT
      USE YOMLEG   , ONLY : RW       ,RMU
      USE YOMMP    , ONLY : MYSETB   ,NSTA     ,NONL     ,MYLATS   ,
     &            NPTRFLOFF
      USE YOMGCO   , ONLY : STRSU    ,STRSV    ,FCHAS    ,FRSOS    ,
     &            FHUMS    ,RUIST    ,FCHLL    ,FCHLN    ,FCHSS    ,
     &            FHUML    ,FHUMN    ,FRLDS    ,QWPRO    ,TMAX2    ,
     &            TMIN2    ,HSNOW    ,TSUR2    ,TSTS     ,TSFL
      USE YOMDPHY  , ONLY : NTOZ2D   ,NTOZ3D   ,NTSSG

#ifdef DOC

!**** *SUGEM2*  - Initialize geometry parameters - part 2

!     Purpose.
!     --------
!           Initialize geometry

!**   Interface.
!     ----------
!        *CALL* *SUGEM2

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        COMMON YOMGEM

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        None

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-10-15

!        Radmila Bubnova 92-07-02: remove "set up" of the vertical
!                                  system outside this subroutine.
!        D. Giard : 93-04-30 : computation of R4JP,RC2P1,RC2M1,RCOR0,RCOR1,
!                              (RCOR2) moved to SUGEM1 ; RCOR0,RCOR1,RCOR2
!                              in YOMGEM now.
!        P. Marquet : 96-09-18 : Unsigned modifs (15R2) of G. Mosdzynski
!                            COUPLED DIAG. allocations moved from suallo
!        K. YESSAD: (MARCH 1997): corrections of some bugs.
!          - define NGPLAT for NSTTYP=2.
!          - correct initialisation of geometrical quantities for
!            extra-longitudes and polar and extra-polar latitudes if
!            not distributed memory, correction of a array out of bounds
!            for RW.
!          - replace NLOEN by NLOENG, NDGSA by NDGSAG, NDGEN by NDGENG.
!        V. CASSE: (SPRING 1997): F90 writing, removal of double precision
!          computations.
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)

!     ------------------------------------------------------------------
      INTEGER ISTA(NDGSAG:NDGENG)
      REAL ZPARITY(1)

#include "fcdble.h"

!     ------------------------------------------------------------------

!*       1.    ALLOCATE ARRAYS 
!              ---------------

      LLP = NPRINTLEV.GE.1 .OR. LALLOPR
      IU = NULOUT
      ALLOCATE(RCORI  (NBDYSZ))
      IF(LLP)WRITE(IU,9) 'RCORI    ',SIZE(RCORI    ),SHAPE(RCORI    )
      ALLOCATE(GEMU   (NBDYSZ))
      IF(LLP)WRITE(IU,9) 'GEMU     ',SIZE(GEMU     ),SHAPE(GEMU     )
      ALLOCATE(GSQM2  (NBDYSZ))
      IF(LLP)WRITE(IU,9) 'GSQM2    ',SIZE(GSQM2    ),SHAPE(GSQM2    )
      ALLOCATE(GELAM  (NBDYSZ))
      IF(LLP)WRITE(IU,9) 'GELAM    ',SIZE(GELAM    ),SHAPE(GELAM    )
      ALLOCATE(GELAT  (NBDYSZ))
      IF(LLP)WRITE(IU,9) 'GELAT    ',SIZE(GELAT    ),SHAPE(GELAT    )
      ALLOCATE(GECLO  (NBDYSZ))
      IF(LLP)WRITE(IU,9) 'GECLO    ',SIZE(GECLO    ),SHAPE(GECLO    )
      ALLOCATE(GESLO  (NBDYSZ))
      IF(LLP)WRITE(IU,9) 'GESLO    ',SIZE(GESLO    ),SHAPE(GESLO    )
      ALLOCATE(GM     (NBDYSZ))
      IF(LLP)WRITE(IU,9) 'GM       ',SIZE(GM       ),SHAPE(GM       )
      ALLOCATE(GOMVRL (NBDYSZ))
      IF(LLP)WRITE(IU,9) 'GOMVRL   ',SIZE(GOMVRL   ),SHAPE(GOMVRL   )
      ALLOCATE(GOMVRM (NBDYSZ))
      IF(LLP)WRITE(IU,9) 'GOMVRM   ',SIZE(GOMVRM   ),SHAPE(GOMVRM   )
      ALLOCATE(GNORDL (NBDYSZ))
      IF(LLP)WRITE(IU,9) 'GNORDL   ',SIZE(GNORDL   ),SHAPE(GNORDL   )
      ALLOCATE(GNORDM (NBDYSZ))
      IF(LLP)WRITE(IU,9) 'GNORDM   ',SIZE(GNORDM   ),SHAPE(GNORDM   )
      ALLOCATE(GAW (NBDYSZ))
      IF(LLP)WRITE(IU,9) 'GAW      ',SIZE(GAW      ),SHAPE(GAW      )
      LLSERIALOZON=.NOT.LMESSP.AND.(NTOZ3D.GT.0.OR.NTOZ2D.GT.0)
      IF (LLSERIALOZON) THEN
        ALLOCATE(NGPLAT (NBDYSZ))
        IF(LLP)WRITE(IU,9) 'NGPLAT   ',SIZE(NGPLAT   ),SHAPE(NGPLAT   )
      ENDIF

      ALLOCATE(RCOLON (NBDYSZ))
      IF(LLP)WRITE(IU,9) 'RCOLON   ',SIZE(RCOLON   ),SHAPE(RCOLON   )
      ALLOCATE(RSILON (NBDYSZ))
      IF(LLP)WRITE(IU,9) 'RSILON   ',SIZE(RSILON   ),SHAPE(RSILON   )
      IF (LRPLANE) THEN
        ALLOCATE(RINDX  (NBDYSZ))
        IF(LLP)WRITE(IU,9) 'RINDX    ',SIZE(RINDX    ),SHAPE(RINDX    )
        ALLOCATE(RINDY  (NBDYSZ))
        IF(LLP)WRITE(IU,9) 'RINDY    ',SIZE(RINDY    ),SHAPE(RINDY    )
      ENDIF

      ALLOCATE(OROG   (NBDYSZ))
      IF(LLP)WRITE(IU,9) 'OROG     ',SIZE(OROG     ),SHAPE(OROG     )
      ALLOCATE(OROGL  (NBDYSZ))
      IF(LLP)WRITE(IU,9) 'OROGL    ',SIZE(OROGL    ),SHAPE(OROGL    )
      ALLOCATE(OROGM  (NBDYSZ))
      IF(LLP)WRITE(IU,9) 'OROGM    ',SIZE(OROGM    ),SHAPE(OROGM    )
      IF(LNHDYN) THEN
        ALLOCATE(OROGLL (NBDYSZ))
        IF(LLP)WRITE(IU,9) 'OROGLL   ',SIZE(OROGLL   ),SHAPE(OROGLL   )
        ALLOCATE(OROGMM (NBDYSZ))
        IF(LLP)WRITE(IU,9) 'OROGMM   ',SIZE(OROGMM   ),SHAPE(OROGMM   )
        ALLOCATE(OROGLM (NBDYSZ))
        IF(LLP)WRITE(IU,9) 'OROGLM   ',SIZE(OROGLM   ),SHAPE(OROGLM   )
      ENDIF

!     COUPLED FIELDS DIAGNOSTICS

      IF(NFRCO.NE.0) THEN
        ALLOCATE(STRSU(NBDYSZ))
        IF(LLP)WRITE(IU,9) 'STRSU    ',SIZE(STRSU),SHAPE(STRSU)
        ALLOCATE(STRSV(NBDYSZ))
        IF(LLP)WRITE(IU,9) 'STRSV    ',SIZE(STRSV),SHAPE(STRSV)
        ALLOCATE(FCHAS(NBDYSZ,NTSSG+1))
        IF(LLP)WRITE(IU,9) 'FCHAS    ',SIZE(FCHAS),SHAPE(FCHAS)
        ALLOCATE(FRSOS(NBDYSZ,NTSSG+1))
        IF(LLP)WRITE(IU,9) 'FRSOS    ',SIZE(FRSOS),SHAPE(FRSOS)
        ALLOCATE(FHUMS(NBDYSZ,NTSSG+1))
        IF(LLP)WRITE(IU,9) 'FHUMS    ',SIZE(FHUMS),SHAPE(FHUMS)
        ALLOCATE(RUIST(NBDYSZ))
        IF(LLP)WRITE(IU,9) 'RUIST    ',SIZE(RUIST),SHAPE(RUIST)
        ALLOCATE(FCHLL(NBDYSZ,NTSSG+1))
        IF(LLP)WRITE(IU,9) 'FCHLL    ',SIZE(FCHLL),SHAPE(FCHLL)
        ALLOCATE(FCHLN(NBDYSZ,NTSSG+1))
        IF(LLP)WRITE(IU,9) 'FCHLN    ',SIZE(FCHLN),SHAPE(FCHLN)
        ALLOCATE(FCHSS(NBDYSZ,NTSSG+1))
        IF(LLP)WRITE(IU,9) 'FCHSS    ',SIZE(FCHSS),SHAPE(FCHSS)
        ALLOCATE(FHUML(NBDYSZ))
        IF(LLP)WRITE(IU,9) 'FHUML    ',SIZE(FHUML),SHAPE(FHUML)
        ALLOCATE(FHUMN(NBDYSZ))
        IF(LLP)WRITE(IU,9) 'FHUMN    ',SIZE(FHUMN),SHAPE(FHUMN)
        ALLOCATE(FRLDS(NBDYSZ))
        IF(LLP)WRITE(IU,9) 'FRLDS    ',SIZE(FRLDS),SHAPE(FRLDS)
        ALLOCATE(QWPRO(NBDYSZ))
        IF(LLP)WRITE(IU,9) 'QWPRO    ',SIZE(QWPRO),SHAPE(QWPRO)
        ALLOCATE(TMAX2(NBDYSZ))
        IF(LLP)WRITE(IU,9) 'TMAX2    ',SIZE(TMAX2),SHAPE(TMAX2)
        ALLOCATE(TMIN2(NBDYSZ))
        IF(LLP)WRITE(IU,9) 'TMIN2    ',SIZE(TMIN2),SHAPE(TMIN2)
        ALLOCATE(HSNOW(NBDYSZ))
        IF(LLP)WRITE(IU,9) 'HSNOW    ',SIZE(HSNOW),SHAPE(HSNOW)
        ALLOCATE(TSUR2(NBDYSZ))
        IF(LLP)WRITE(IU,9) 'TSUR2    ',SIZE(TSUR2),SHAPE(TSUR2)
        ALLOCATE(TSTS(NBDYSZ))
        IF(LLP)WRITE(IU,9) 'TSTS     ',SIZE(TSTS),SHAPE(TSTS)
        ALLOCATE(TSFL(NBDYSZ))
        IF(LLP)WRITE(IU,9) 'TSFL     ',SIZE(TSFL),SHAPE(TSFL)
      ENDIF

 9    FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

!     ------------------------------------------------------------------

!*       2.    Initialize part of YOMGC.
!              -------------------------

      IF (LMESSP) THEN
        ISTLAT=1
        IENDLAT=NDGENL
      ELSE
        ISTLAT=NDGSAG
        IENDLAT=NDGENG
      ENDIF

      IF(NSTTYP.EQ.1)THEN

!       2.1  Case NSTTYP=1.

        IF (LOUTPUT) WRITE(UNIT=NULOUT,FMT='('' ******** NSTTYP=1'')')
        ZUS2C = 0.5 / RSTRET
        DO JGL = ISTLAT,IENDLAT
          IGLG=MYLATS(JGL)
          IF (LRPOLE) THEN
            IF ((IGLG.LT.0).OR.(IGLG.GT.NDGLG+1)) THEN
              ZINCR=RPI
            ELSE
              ZINCR=0.
            ENDIF
          ELSE
            IF ((IGLG.LE.0).OR.(IGLG.GE.NDGLG+1)) THEN
              ZINCR=RPI
            ELSE
              ZINCR=0.
            ENDIF
          ENDIF
          ZDPISNL= 2*RPI/REAL(NLOENG(IGLG))
          ZMUNUM = RC2M1 + RC2P1 * RMU(IGLG)
          ZMUDEN = RC2P1 + RC2M1 * RMU(IGLG)
          ZGEMU  = ZMUNUM / ZMUDEN
          ZGSQM2 = SQRT(1.-ZGEMU*ZGEMU)
          ZGM    = ZMUDEN*ZUS2C
          ZRCORI = 2.*ROMEGA*ZGEMU
          ZGOMVRL= 2.*ROMEGA*RA*ZGSQM2
          IF( LMESSP )THEN
            IROF=NSTAGP(JGL)-1
          ELSE
            IROF=NSTAGP(JGL)
          ENDIF
          DO JLON = NSTA(NPTRFLOFF+JGL,MYSETB),
     &           NSTA(NPTRFLOFF+JGL,MYSETB)+NONL(NPTRFLOFF+JGL,MYSETB)-1
            IROF=IROF+1
            RCORI(IROF)=ZRCORI
            GEMU (IROF)=ZGEMU
            GSQM2(IROF)=ZGSQM2
            GELAM(IROF)=ZINCR+ZDPISNL*REAL(JLON-1)
            GELAT(IROF)=ASIN(ZGEMU)
            GECLO(IROF)=COS(GELAM(IROF))
            GESLO(IROF)=SIN(GELAM(IROF))
            GM   (IROF)=ZGM
            IF (LLSERIALOZON) NGPLAT(IROF)=IGLG
            GOMVRL(IROF)=ZGOMVRL
            GOMVRM(IROF)=0.
            GNORDL(IROF)=0.
            GNORDM(IROF)=1.
            IF ((.NOT.LMESSP).AND.(IGLG.LT.1.OR.IGLG.GT.NDGL)) THEN
!             zero is definite value for poles, provisional value for other
!             extrapolar latitudes before call to EXTPOLB.
              GAW(IROF)=0.
            ELSE
              GAW(IROF)=RW(IGLG)/(REAL(NLOENG(IGLG))*GM(IROF)**2)
            ENDIF
          ENDDO
        ENDDO

      ELSEIF(NSTTYP.EQ.2)THEN

!       2.2  Case NSTTYP=2.

        IF (LOUTPUT) WRITE(UNIT=NULOUT,FMT='('' ******** NSTTYP=2'')')

        Z2C   = 2. * RSTRET
        ZC2P1 = RSTRET* RSTRET+1.
        ZC2M1 = RSTRET* RSTRET-1.
        ZSLAP = RMUCEN
        ZCLAP = SQRT(1. - ZSLAP*ZSLAP)
        ZSLOP = SIN(RLOCEN)
        ZCLOP = COS(RLOCEN)
        Z2OMR = 2.*ROMEGA*RA

        DO  JGL = ISTLAT,IENDLAT
          IGLG  = MYLATS(JGL)
          IF (LRPOLE) THEN
            IF ((IGLG.LT.0).OR.(IGLG.GT.NDGLG+1)) THEN
              ZINCR=RPI
            ELSE
              ZINCR=0.
            ENDIF
          ELSE
            IF ((IGLG.LE.0).OR.(IGLG.GE.NDGLG+1)) THEN
              ZINCR=RPI
            ELSE
              ZINCR=0.
            ENDIF
          ENDIF
          ZDPISNL= 2.*RPI/REAL(NLOENG(IGLG))
          ZSLAC = RMU(IGLG)
          ZCLAC = SQRT(1.-RMU(IGLG)*RMU(IGLG))
          ZA    = 1. / (ZC2P1 + ZC2M1 * ZSLAC)
          ZGM   = (ZC2P1 + ZC2M1 * ZSLAC) / Z2C
          ZB    = ZC2M1 + ZC2P1 * ZSLAC

          IF( LMESSP )THEN
            IROF=NSTAGP(JGL)-1
          ELSE
            IROF=NSTAGP(JGL)
          ENDIF
          DO JLON = NSTA(NPTRFLOFF+JGL,MYSETB),
     &          NSTA(NPTRFLOFF+JGL,MYSETB)+NONL(NPTRFLOFF+JGL,MYSETB)-1
            IROF=IROF+1
            ZSLOC= SIN( ZINCR+ZDPISNL*REAL(JLON-1) )
            ZCLOC= COS( ZINCR+ZDPISNL*REAL(JLON-1) )
            GEMU(IROF)  = ZA*(Z2C*ZCLAP*ZCLAC*ZCLOC+ZB*ZSLAP)
            GELAT(IROF) = ASIN(GEMU(IROF))
            GSQM2(IROF) = SQRT(1.-GEMU(IROF)*GEMU(IROF))
            ZQM2        = 1. / GSQM2(IROF)
            RCORI(IROF) = 2. * ROMEGA * GEMU(IROF)
            GM   (IROF) = ZGM
            IF (LLSERIALOZON) NGPLAT(IROF)= IGLG

            ZD = ZA * ZQM2
            ZCLO = ZD *( ZB*ZCLAP*ZCLOP - Z2C*ZCLAC*
     &                  (ZSLAP*ZCLOC*ZCLOP-ZSLOP*ZSLOC) )
            ZSLO = ZD *( ZB*ZCLAP*ZSLOP - Z2C*ZCLAC*
     &                  (ZSLAP*ZCLOC*ZSLOP+ZCLOP*ZSLOC) )
            ZSLO = MIN(1.,MAX(-1.,ZSLO))
            GECLO(IROF) = ZCLO
            GESLO(IROF) = ZSLO
            GELAM(IROF) = SIGN(1.,ZCLO) * ASIN(ZSLO) - RPI *
     &                ( MIN(SIGN(1.,ZCLO),0.) + MIN(SIGN(2.,ZSLO),0.)
     &                 +MIN(SIGN(1.,ZCLO),0.) * MIN(SIGN(2.,ZSLO),0.) )

            ZCA1 = (Z2C*ZSLAP*ZCLAC-ZB*ZCLAP*ZCLOC) * ZA
            ZSA1 = -ZCLAP*ZSLOC
            GOMVRL(IROF) =  Z2OMR * ZCA1
            GOMVRM(IROF) = -Z2OMR * ZSA1
            GNORDL(IROF) = ZSA1 * ZQM2
            GNORDM(IROF) = ZCA1 * ZQM2
            IF ((.NOT.LMESSP).AND.(IGLG.LT.1.OR.IGLG.GT.NDGL)) THEN
!             zero is definite value for poles, provisional value for other
!             extrapolar latitudes before call to EXTPOLB.
              GAW(IROF)=0.
            ELSE
              GAW(IROF)=RW(IGLG)/(REAL(NLOENG(IGLG))*GM(IROF)**2)
            ENDIF
          ENDDO
        ENDDO

      ELSE

!       2.3  Case NSTTYP >2 or <1.

        WRITE(UNIT=NULOUT,FMT='('' ERROR NSTTYP '')')
        CALL ABOR1(' SUGEM2 ')

      ENDIF

!     ------------------------------------------------------------------

!*       3.    Extra-longitudes extensions.
!              ----------------------------

      IF (.NOT.LMESSP) THEN
        DO JGL=NDGSAG,NDGENG
          IOFF=NSTAGP(JGL)
          RCORI  (0            +IOFF)=RCORI  (NLOENG(JGL)+IOFF)
          RCORI  (NLOENG(JGL)+1+IOFF)=RCORI  (1          +IOFF)
          RCORI  (NLOENG(JGL)+2+IOFF)=RCORI  (2          +IOFF)
          GEMU   (0            +IOFF)=GEMU   (NLOENG(JGL)+IOFF)
          GEMU   (NLOENG(JGL)+1+IOFF)=GEMU   (1          +IOFF)
          GEMU   (NLOENG(JGL)+2+IOFF)=GEMU   (2          +IOFF)
          GSQM2  (0            +IOFF)=GSQM2  (NLOENG(JGL)+IOFF)
          GSQM2  (NLOENG(JGL)+1+IOFF)=GSQM2  (1          +IOFF)
          GSQM2  (NLOENG(JGL)+2+IOFF)=GSQM2  (2          +IOFF)
          GELAM  (0            +IOFF)=GELAM  (NLOENG(JGL)+IOFF)
          GELAM  (NLOENG(JGL)+1+IOFF)=GELAM  (1          +IOFF)
          GELAM  (NLOENG(JGL)+2+IOFF)=GELAM  (2          +IOFF)
          GELAT  (0            +IOFF)=GELAT  (NLOENG(JGL)+IOFF)
          GELAT  (NLOENG(JGL)+1+IOFF)=GELAT  (1          +IOFF)
          GELAT  (NLOENG(JGL)+2+IOFF)=GELAT  (2          +IOFF)
          GECLO  (0            +IOFF)=GECLO  (NLOENG(JGL)+IOFF)
          GECLO  (NLOENG(JGL)+1+IOFF)=GECLO  (1          +IOFF)
          GECLO  (NLOENG(JGL)+2+IOFF)=GECLO  (2          +IOFF)
          GESLO  (0            +IOFF)=GESLO  (NLOENG(JGL)+IOFF)
          GESLO  (NLOENG(JGL)+1+IOFF)=GESLO  (1          +IOFF)
          GESLO  (NLOENG(JGL)+2+IOFF)=GESLO  (2          +IOFF)
          GM     (0            +IOFF)=GM     (NLOENG(JGL)+IOFF)
          GM     (NLOENG(JGL)+1+IOFF)=GM     (1          +IOFF)
          GM     (NLOENG(JGL)+2+IOFF)=GM     (2          +IOFF)
          GOMVRL (0            +IOFF)=GOMVRL (NLOENG(JGL)+IOFF)
          GOMVRL (NLOENG(JGL)+1+IOFF)=GOMVRL (1          +IOFF)
          GOMVRL (NLOENG(JGL)+2+IOFF)=GOMVRL (2          +IOFF)
          GOMVRM (0            +IOFF)=GOMVRM (NLOENG(JGL)+IOFF)
          GOMVRM (NLOENG(JGL)+1+IOFF)=GOMVRM (1          +IOFF)
          GOMVRM (NLOENG(JGL)+2+IOFF)=GOMVRM (2          +IOFF)
          GNORDL (0            +IOFF)=GNORDL (NLOENG(JGL)+IOFF)
          GNORDL (NLOENG(JGL)+1+IOFF)=GNORDL (1          +IOFF)
          GNORDL (NLOENG(JGL)+2+IOFF)=GNORDL (2          +IOFF)
          GNORDM (0            +IOFF)=GNORDM (NLOENG(JGL)+IOFF)
          GNORDM (NLOENG(JGL)+1+IOFF)=GNORDM (1          +IOFF)
          GNORDM (NLOENG(JGL)+2+IOFF)=GNORDM (2          +IOFF)
          GAW    (0            +IOFF)=GAW    (NLOENG(JGL)+IOFF)
          GAW    (NLOENG(JGL)+1+IOFF)=GAW    (1          +IOFF)
          GAW    (NLOENG(JGL)+2+IOFF)=GAW    (2          +IOFF)
          IF (LLSERIALOZON) THEN
            NGPLAT (0            +IOFF)=NGPLAT (NLOENG(JGL)+IOFF)
            NGPLAT (NLOENG(JGL)+1+IOFF)=NGPLAT (1          +IOFF)
            NGPLAT (NLOENG(JGL)+2+IOFF)=NGPLAT (2          +IOFF)
          ENDIF
        ENDDO
      ENDIF
!     ------------------------------------------------------------------

!*       4.    Initialize trigonometric lines of longitudes.
!              ---------------------------------------------

      DO JGL = ISTLAT,IENDLAT
        IGLG=MYLATS(JGL)
        IF (LRPOLE) THEN
          IF ((IGLG.LT.0).OR.(IGLG.GT.NDGLG+1)) THEN
            ZINCR=RPI
          ELSE
            ZINCR=0.
          ENDIF
        ELSE
          IF ((IGLG.LE.0).OR.(IGLG.GE.NDGLG+1)) THEN
            ZINCR=RPI
          ELSE
            ZINCR=0.
          ENDIF
        ENDIF
        ZDPISNL=2.*RPI/REAL(NLOENG(IGLG))
        IF ( LMESSP ) THEN
          IROF=NSTAGP(JGL)-1
        ELSE
          IROF=NSTAGP(JGL)
        ENDIF
        DO JLON=NSTA(NPTRFLOFF+JGL,MYSETB),NSTA(NPTRFLOFF+JGL,MYSETB)
     &            +NONL(NPTRFLOFF+JGL,MYSETB)-1
          IROF=IROF+1
          ZLON=ZINCR+ZDPISNL*REAL(JLON-1)
          RCOLON(IROF)=COS(ZLON)
          RSILON(IROF)=SIN(ZLON)
          IF (LRPLANE) THEN
            RINDX (IROF)=REAL(JLON)
            RINDY (IROF)=REAL(IGLG)
          ENDIF
        ENDDO
      ENDDO
      IF (.NOT.LMESSP) THEN
        DO JGL = NDGSAG,NDGENG
          IOFF=NSTAGP(JGL)
          RCOLON(0            +IOFF)=RCOLON(NLOENG(JGL)+IOFF)
          RSILON(0            +IOFF)=RSILON(NLOENG(JGL)+IOFF)
          RCOLON(NLOENG(JGL)+1+IOFF)=RCOLON(1          +IOFF)
          RSILON(NLOENG(JGL)+1+IOFF)=RSILON(1          +IOFF)
          RCOLON(NLOENG(JGL)+2+IOFF)=RCOLON(2          +IOFF)
          RSILON(NLOENG(JGL)+2+IOFF)=RSILON(2          +IOFF)
        ENDDO
        IF (LRPLANE) THEN
          DO JGL = NDGSAG,NDGENG
            IOFF=NSTAGP(JGL)
            RINDX (0            +IOFF)=RINDX (NLOENG(JGL)+IOFF)
            RINDY (0            +IOFF)=RINDY (NLOENG(JGL)+IOFF)
            RINDX (NLOENG(JGL)+1+IOFF)=RINDX (1          +IOFF)
            RINDY (NLOENG(JGL)+1+IOFF)=RINDY (1          +IOFF)
            RINDX (NLOENG(JGL)+2+IOFF)=RINDX (2          +IOFF)
            RINDY (NLOENG(JGL)+2+IOFF)=RINDY (2          +IOFF)
          ENDDO
        ENDIF
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUGEM2
