      SUBROUTINE SUFPG1(KFPRGP)
!-----------------------------------------------------------------------

      USE YOMLUN   , ONLY : NULOUT   ,NULNAM   ,NULERR
      USE PARDIM   , ONLY : JPMXLE
      USE YOMCT0   , ONLY : LFPART2  ,NQUAD    ,NPRINTLEV,LELAM    ,
     &            LOUTPUT
      USE YOMCT0B  , ONLY : LECMWF
      USE YOMDIM   , ONLY : NDGLG    ,NFLEVG   ,NSMAX    ,LGPQ     ,
     &            LGPL     ,LGPI     ,LGPA     ,LGPQIN   ,LCLDPIN
      USE YOMFPC   , ONLY : CFPFMT   ,CFPDOM   ,NRFP3S   ,NFPDOM   ,
     &            NFP3S    ,LFPSPEC
      USE YOMFPD   , ONLY : NLAT     ,NLON     ,RLATN    ,RLATS    ,
     &            RLONW    ,RLONE    ,NFPSIZEG ,NFPGP
      USE YOMFPG   , ONLY : NFPMAX   ,NFPRGRI  ,FPVALH   ,FPVBH    ,
     &            RFPMU    ,NFPMEN   ,NFPLEV   ,NFPHTYP  ,NFPTTYP  ,
     &            NFPQUAD  ,NMFPMAX  ,NFPROTEQ ,NFPSOTRP ,NFPGIV0  ,
     &            FPMUCEN  ,FPLOCEN  ,FPSTRET  ,FPBETA   ,FPVP00   ,
     &            FPLX     ,FPLY     ,FPLONR   ,FPLATR   ,FPLON0   ,
     &            FPLAT0   ,FPRPK    ,FPNLGINC ,LFPOLE   ,LFPMAP
      USE YOMGEM   , ONLY : NLOENG   ,VBH      ,VAH      ,NSTTYP   ,
     &            NHTYP    ,RMUCEN   ,RLOCEN   ,RSTRET   ,VP00
      USE YOMCST   , ONLY : RPI
      USE YEMGEO   , ONLY : NROTEQ   ,NSOTRP   ,NGIV0    ,ERPK     ,
     &            ELONR    ,ELATR    ,ELON0    ,ELAT0    ,ELX      ,
     &            ELY      ,EBETA    ,LMAP

#ifdef DOC
!**** *SUFPG1*  - INITIALIZE OUTPUT GEOMETRY PARAMETRES (Full-POS)

!     PURPOSE.
!     --------
!        SETS DEFAULT VALUES, THEN READS NAMELIST NAMFPG AND CHECKS IT.

!**   INTERFACE. *CALL* *SUFPG1*
!     ----------

!        EXPLICIT ARGUMENTS :
!        ------------------
!        OUTPUT:
!        KFPRGP : Number of points on the (complete) output grid.
!                 (DM-global).

!        IMPLICIT ARGUMENTS
!        ------------------
!        PARDIM, YOMDIM
!        PARFPOS
!        YOMFPC, YOMFPD
!        YOMFPG, NAMFPG
!        YOMVV1, YOMGEM, YOMLEG
!        YOMCST

!     EXTERNALS.
!     ----------
!      Calls SUGAW, REMARK2
!      Called by SUFPG.

!     AUTHOR.    RYAD EL KHATIB *METEO-FRANCE*
!     -------
!     MODIFICATIONS.
!     --------------
!        970304 ORIGINAL from previous SUFPG+SUEFPG
!        9703   K.YESSAD: parallelisation of FULL-POS.
#endif
!-----------------------------------------------------------------------
      IMPLICIT LOGICAL(L)
#include "namfpg.h"

!     DUMMY:
      INTEGER,INTENT(OUT)  :: KFPRGP

!     LOCAL:
      CHARACTER*39 CL
      REAL ZW(NLAT(1)), ZSQM2(NLAT(1))
      DOUBLE PRECISION DLFPMU(NLAT(1))
!-----------------------------------------------------------------------

!*       1. SET DEFAULT VALUES
!           -------------------

      ZEPS = 1.E-10
      ZRDTODG=180./RPI

      NFPLEV = NFLEVG
      FPVP00 = VP00
      DO JLEV = 0,NFLEVG
        FPVALH(JLEV) = VAH(JLEV)
        FPVBH (JLEV) = VBH(JLEV)
      ENDDO

      IF (.NOT.LELAM) THEN
        IF (CFPFMT.EQ.'GAUSS'.OR.CFPFMT.EQ.'MODEL') THEN

          FPSTRET = RSTRET
          NFPTTYP = NSTTYP
          FPMUCEN = RMUCEN
          FPLOCEN = RLOCEN
          NFPQUAD = NQUAD
          IF (CFPFMT.EQ.'MODEL') THEN
            LFPOLE = .TRUE.
          ELSE
            LFPOLE = .FALSE.
          ENDIF
          IF (NLAT(1).EQ.NDGLG) THEN
            NFPHTYP = NHTYP
            DO JGL = 1,NDGLG
              NFPRGRI(JGL) = NLOENG(JGL)
            ENDDO
          ELSE
            NFPHTYP = 0
            DO JGL = 1,NLAT(1)
              NFPRGRI(JGL) = NLON(1)
            ENDDO
          ENDIF
          FPNLGINC = 1.         

          NFPMAX(1) = NSMAX
          NMFPMAX   = 1

          NFPROTEQ = 0
          FPLONR = 0.
          FPLATR = 0.
          FPLON0 = 0.
          FPLAT0 = 0.
          FPRPK = -9.
          NFPSOTRP = 0
          NFPGIV0 = 0
          FPBETA = 0.
          FPLX = 0.
          FPLY = 0.
          LFPMAP = .TRUE.

        ELSEIF (CFPFMT.EQ.'LALON') THEN

          FPSTRET = 1.
          NFPTTYP = 1
          FPMUCEN = 1.
          FPLOCEN = 0.
          NFPQUAD = 1
          LFPOLE = .FALSE.
          NFPHTYP = 0
          FPNLGINC = 1.         

          DO J = 1, NFPDOM
            NFPMAX(J) = MIN(
     &                (NLON(J)*360/MAX(RLONE(J)-RLONW(J),ZEPS)-1)/3,
     &                (NLAT(J)*360/MAX(RLATN(J)-RLATS(J),ZEPS)-1)/3)
          ENDDO
          NMFPMAX = 1

          NFPROTEQ = 0
          FPLONR = 0.
          FPLATR = 0.
          FPLON0 = 0.
          FPLAT0 = 0.
          FPRPK = -9.
          NFPSOTRP = 0
          NFPGIV0 = 0
          FPBETA = 0.
          FPLX = 0.
          FPLY = 0.
          LFPMAP = .TRUE.

        ELSEIF (CFPFMT.EQ.'LELAM') THEN

          FPSTRET = 1.
          NFPTTYP = 1
          FPMUCEN = 1.
          FPLOCEN = 0.
          NFPQUAD = 1
          LFPOLE = .FALSE.
          NFPHTYP = 0
          DO JGL = 1,NLAT(1)
            NFPRGRI(JGL) = NLON(1)
          ENDDO
          FPNLGINC = 1.         

          NFPMAX(1) = INT(REAL(NLAT(1)-1)/3.+ZEPS)
          NMFPMAX   = INT(REAL(NLON(1)-1)/3.+ZEPS)

          LFPMAP = .TRUE.
          FPLX = 5448300.
          FPLY = 5448300.
          NFPROTEQ = 0
          FPLONR = 0.
          FPLATR = 0.
          NFPGIV0 = 0
          FPBETA = 0.
          IF     (CFPDOM(1).EQ.'BELG') THEN
            FPLON0 = 2.57831001
            FPLAT0 = 46.46884918
            FPRPK = 0.725
            NFPSOTRP = 1
          ELSEIF (CFPDOM(1).EQ.'SLOV') THEN
            FPLON0 = 17.0
            FPLAT0 = 46.24470064
            FPRPK = 0.7223
            NFPSOTRP = 1
          ELSEIF (CFPDOM(1).EQ.'MARO') THEN
            FPLON0 = -7.0
            FPLAT0 = 31.56059436
            FPRPK = 0.5234
            NFPSOTRP = 1
          ELSEIF (CFPDOM(1).EQ.'OPMA') THEN
            FPLON0 = -7.0
            FPLAT0 = 31.56059436
            FPRPK = 0.5234
            NFPSOTRP = 1
          ELSEIF (CFPDOM(1).EQ.'LACE') THEN
            FPLON0 = 17.
            FPLAT0 = 46.24470064
            FPRPK = 0.7223
            NFPSOTRP = 1
          ELSEIF (CFPDOM(1).EQ.'ROUM') THEN
            FPLON0 = 25.0
            FPLAT0 = 44.77301983
            FPRPK = 0.7043
            NFPSOTRP = 1
          ELSE
!           Domain ALADIN-FRANCE
            FPLON0 = 2.57831001
            FPLAT0 = 46.46884918
            FPRPK = 0.725
            NFPSOTRP = 1
          ENDIF

        ENDIF
      ELSE
        IF (CFPFMT.EQ.'GAUSS') THEN                    

          FPSTRET = 1.
          NFPTTYP = 1
          FPMUCEN = 1
          FPLOCEN = 0.
          NFPQUAD = 1
          LFPOLE = .FALSE.
          NFPHTYP = 0
          DO JGL = 1,NLAT(1)
            NFPRGRI(JGL) = NLON(1)
          ENDDO
          FPNLGINC = 1.         

          NFPMAX(1) = INT(REAL(NLON(1)-1)/3.+ZEPS)
          NMFPMAX   = 1

          NFPROTEQ = 0
          FPLONR = 0.
          FPLATR = 0.
          FPLON0 = 0.
          FPLAT0 = 0.
          FPRPK = -9.
          NFPSOTRP = 0
          NFPGIV0 = 0
          FPBETA = 0.
          FPLX = 0.
          FPLY = 0.
          LFPMAP = .TRUE.

        ELSEIF (CFPFMT.EQ.'LALON') THEN

          FPSTRET = 1.
          NFPTTYP = 1
          FPMUCEN = 1.
          FPLOCEN = 0.
          NFPQUAD = 1
          LFPOLE = .FALSE.
          NFPHTYP = 0
          FPNLGINC = 1.         

          DO J = 1, NFPDOM
            NFPMAX(J) = MIN(
     &      INT(REAL(NLON(J)-1)/3.+ZEPS),
     &      INT(REAL(NLAT(J)-1)/3.+ZEPS))
          ENDDO
          NMFPMAX = 1

          NFPROTEQ = NROTEQ
          FPLONR=ELONR*ZRDTODG
          FPLATR=ELATR*ZRDTODG
          FPLON0=ELON0*ZRDTODG
          FPLAT0=ELAT0*ZRDTODG
          FPRPK=ERPK
          NFPSOTRP=NSOTRP
          NFPGIV0=NGIV0
          FPBETA=EBETA*ZRDTODG
          FPLX=ELX
          FPLY=ELY
          LFPMAP=LMAP

        ELSEIF (CFPFMT.EQ.'LELAM'.OR.CFPFMT.EQ.'MODEL') THEN

          FPSTRET = 1.
          NFPTTYP = 1
          FPMUCEN = 1.
          FPLOCEN = 0.
          NFPQUAD = 1
          LFPOLE = .FALSE.
          NFPHTYP = 0
          DO JGL = 1,NLAT(1)
            NFPRGRI(JGL) = NLON(1)
          ENDDO
          FPNLGINC = 1.         

          NFPMAX(1) = INT(REAL(NLAT(1)-1)/3.+ZEPS)
          NMFPMAX   = INT(REAL(NLON(1)-1)/3.+ZEPS)

          NFPROTEQ = NROTEQ
          FPLONR=ELONR*ZRDTODG
          FPLATR=ELATR*ZRDTODG
          FPLON0=ELON0*ZRDTODG
          FPLAT0=ELAT0*ZRDTODG
          FPRPK=ERPK
          NFPSOTRP=NSOTRP
          NFPGIV0=NGIV0
          FPBETA=EBETA*ZRDTODG
          FPLX=ELX
          FPLY=ELY
          LFPMAP=LMAP

        ENDIF
      ENDIF


!*       2. READ NAMELIST
!           -------------

      CALL POSNAM(NULNAM,'NAMFPG')
      READ(NULNAM,NAMFPG)
      CALL DFLTVV1(LECMWF,NFPLEV,FPVALH,FPVBH,FPVP00)
      CALL POSNAM(NULNAM,'NAMFPG')
      READ(NULNAM,NAMFPG)


!*       3. CHECK VALUES
!           ------------

      IF (LFPSPEC.AND..NOT.LFPART2) THEN     ! prepare for horizontal interpolations only
        NFPLEV = NFLEVG
        FPVP00 = VP00
        DO JLEV = 0,NFLEVG
          FPVALH(JLEV) = VAH(JLEV)
          FPVBH (JLEV) = VBH(JLEV)
        ENDDO
      ENDIF

      IF (CFPFMT.EQ.'MODEL'.AND..NOT.LELAM) THEN

        FPSTRET = RSTRET
        NFPTTYP = NSTTYP
        FPMUCEN = RMUCEN
        FPLOCEN = RLOCEN
        NFPQUAD = NQUAD
        LFPOLE = .TRUE.
        NFPHTYP = NHTYP
        DO JGL = 1,NDGLG
          NFPRGRI(JGL) = NLOENG(JGL)
        ENDDO
        FPNLGINC = 1.        

        NFPMAX(1) = NSMAX
        NMFPMAX   = 1

        NFPROTEQ = 0
        FPLONR = 0.
        FPLATR = 0.
        FPLON0 = 0.
        FPLAT0 = 0.
        FPRPK = -9.
        NFPSOTRP = 0
        NFPGIV0 = 0
        FPBETA = 0.
        FPLX = 0.
        FPLY = 0.
        LFPMAP = .TRUE.

      ELSEIF (CFPFMT.EQ.'LALON') THEN

        FPSTRET = 1.
        NFPTTYP = 1
        FPMUCEN = 1.
        FPLOCEN = 0.
        NFPQUAD = 1
        LFPOLE = .FALSE.
        NFPHTYP = 0
        FPNLGINC = 1.         

        IF (.NOT.LELAM) THEN
          DO J = 1, NFPDOM
            NFPMAX(J) = MIN(
     &              (NLON(J)*360/MAX(RLONE(J)-RLONW(J),ZEPS)-1)/3,
     &              (NLAT(J)*360/MAX(RLATN(J)-RLATS(J),ZEPS)-1)/3)
          ENDDO
        ELSE
          DO J = 1, NFPDOM
            NFPMAX(J) = MIN(
     &               INT(REAL(NLON(J)-1)/3.+ZEPS),
     &               INT(REAL(NLAT(J)-1)/3.+ZEPS))
          ENDDO
        ENDIF
        NMFPMAX = 1

        NFPROTEQ = 0
        FPLONR = 0.
        FPLATR = 0.
        FPLON0 = 0.
        FPLAT0 = 0.
        FPRPK = -9.
        NFPSOTRP = 0
        NFPGIV0 = 0
        FPBETA = 0.
        FPLX = 0.
        FPLY = 0.
        LFPMAP = .TRUE.

      ELSEIF (CFPFMT.EQ.'MODEL'.AND.LELAM) THEN

        FPSTRET = 1.
        NFPTTYP = 1
        FPMUCEN = 1.
        FPLOCEN = 0.
        NFPQUAD = 1
        LFPOLE = .FALSE.
        NFPHTYP = 0
        DO JGL = 1,NLAT(1)
          NFPRGRI(JGL) = NLON(1)
        ENDDO
        FPNLGINC = 1.         

        NFPMAX(1) = INT(REAL(NLAT(1)-1)/3.+ZEPS)
        NMFPMAX   = INT(REAL(NLON(1)-1)/3.+ZEPS)

        NFPROTEQ = NROTEQ
        FPLONR=ELONR*ZRDTODG
        FPLATR=ELATR*ZRDTODG
        FPLON0=ELON0*ZRDTODG
        FPLAT0=ELAT0*ZRDTODG
        FPRPK=ERPK
        NFPSOTRP=NSOTRP
        NFPGIV0=NGIV0
        FPBETA=EBETA*ZRDTODG
        FPLX=ELX
        FPLY=ELY
        LFPMAP=LMAP

      ELSEIF (CFPFMT.EQ.'GAUSS') THEN

        IF (NFPHTYP.EQ.0) THEN
          DO JGL = 1,NLAT(1)
            NFPRGRI(JGL) = NLON(1)
          ENDDO
        ENDIF

        NMFPMAX = 1

        NFPROTEQ = 0
        FPLONR = 0.
        FPLATR = 0.
        FPLON0 = 0.
        FPLAT0 = 0.
        FPRPK = -9.
        NFPSOTRP = 0
        NFPGIV0 = 0
        FPBETA = 0.
        FPLX = 0.
        FPLY = 0.
        LFPMAP = .TRUE.

      ELSEIF (CFPFMT.EQ.'LELAM') THEN

        FPSTRET = 1.
        NFPTTYP = 1
        FPMUCEN = 1.
        FPLOCEN = 0.
        NFPQUAD = 1
        LFPOLE = .FALSE.
        NFPHTYP = 0
        DO JGL = 1,NLAT(1)
          NFPRGRI(JGL) = NLON(1)
        ENDDO
        FPNLGINC = 1.         

      ENDIF

      IF (NFPTTYP.EQ.1) THEN
        FPMUCEN = 1.
        FPLOCEN = 0.
      ENDIF

      IF( LFPART2 ) THEN
        IF( LGPQ ) THEN 
          LGPQIN=.TRUE.
        ELSE
          LGPQIN=.FALSE.
        ENDIF
        IF( LGPI.OR.LGPA.OR.LGPL ) THEN 
          LCLDPIN=.TRUE.
        ELSE
          LCLDPIN=.FALSE.
        ENDIF
      ENDIF

      IERR = 0

      IF (CFPFMT.EQ.'GAUSS'.OR.(CFPFMT.EQ.'MODEL'.AND..NOT.LELAM)) THEN

        IF ((FPSTRET-1.).LT.-ZEPS) THEN
          IERR = IERR+1
          WRITE(NULERR,*)  'FPSTRET<1. FORBIDDEN, CHANGE THE POLE !'
        ENDIF
        IF (NFPTTYP.NE.2.AND.NFPTTYP.NE.1) THEN
          IERR = IERR+1
          WRITE(NULERR,*) 'ERROR NFPTTYP'
        ENDIF
        IF (NFPQUAD.NE.2.AND.NFPQUAD.NE.1) THEN
          IERR = IERR+1
          WRITE(NULERR,*) 'ERROR NFPQUAD'
        ENDIF
        IF (NFPHTYP.NE.2.AND.NFPHTYP.NE.1.AND.NFPHTYP.NE.0) THEN
          IERR = IERR+1
          WRITE(NULERR,*) 'ERROR NFPHTYP'
        ELSEIF (NFPHTYP.NE.0) THEN
          DO JGL = 1, (NLAT(1)+1)/2
            IF (NFPRGRI(JGL).LT.1 .OR. NFPRGRI(JGL).GT.NLON(1)) THEN
              IERR = IERR+1
              WRITE (UNIT=CL,FMT='(''ERROR NFPRGRI('',I3,'')'')') JGL
              WRITE(NULERR,*) CL
              CL = ' '
            ENDIF
          ENDDO
        ENDIF

      ELSEIF (CFPFMT.EQ.'LELAM'.OR.(CFPFMT.EQ.'MODEL'.AND.LELAM)) THEN

        IF (NFPROTEQ.NE.0.AND.NFPROTEQ.NE.1) THEN
          IERR = IERR+1
          WRITE(NULERR,*) 'ERROR NFPROTEQ'
        ENDIF
        IF (NFPSOTRP.NE.0.AND.NFPSOTRP.NE.1.AND.NFPSOTRP.NE.2) THEN
          IERR = IERR+1
          WRITE(NULERR,*) 'ERROR NFPSOTRP'
        ENDIF
        IF (NFPGIV0.NE.0.AND.NFPGIV0.NE.1.AND.
     &      NFPGIV0.NE.2.AND.NFPGIV0.NE.3) THEN
          IERR = IERR+1
          WRITE(NULERR,*) 'ERROR NFPGIV0'
        ENDIF

      ENDIF

      IF (NFPLEV.GT.JPMXLE) THEN
        IERR = IERR+1
        WRITE(NULERR,*)  ' NFPLEV BIGGER THAN PARAMETER JPMXLE'
      ENDIF
      ZATOP=SNGL(FPVALH(0))
      ZABOT=SNGL(FPVALH(NFPLEV))
      ZBTOP=SNGL(FPVBH(0))
      ZBBOT=SNGL(FPVBH(NFPLEV))
      IF ((ABS(ZABOT).GT.ZEPS).OR.
     &    (ABS(ZBTOP).GT.ZEPS).OR.(ABS(ZBBOT-1.).GT.ZEPS)) THEN
        IERR=IERR+1
        WRITE(NULERR,*)  ' WRONG LIMITS *FPVALH* OR *FPVBH*'
      ENDIF
      IF (NFP3S.GT.NFPLEV) THEN
        IERR = IERR+1
        WRITE (UNIT=CL,FMT='(''NFP3S CANNOT BE GREATER THAN NFPLEV'')')
        WRITE(NULERR,*) CL
        CL = ' '
      ENDIF
      DO JLEV = 1, NFP3S
        IF (NRFP3S(JLEV).LT.1 .OR. NRFP3S(JLEV).GT.NFPLEV) THEN
          IERR = IERR+1
          WRITE (UNIT=CL,FMT='(''ERROR NRFP3S('',I3,'')'')') JLEV
          WRITE(NULERR,*) CL
        ENDIF
      ENDDO

      DO J = 1, NFPDOM
        IF (NFPMAX(J).LE.0) THEN
          IERR = IERR+1
          WRITE (UNIT=CL,FMT='(''ERROR NFPMAX('',I2,'')'')') J
          WRITE(NULERR,*) CL
          CL = ' '
        ENDIF
      ENDDO
      IF (NMFPMAX.LE.0) THEN
        IERR = IERR+1
        WRITE (UNIT=CL,FMT='(''ERROR NMFPMAX'')')
        WRITE(NULERR,*) CL
        CL = ' '
      ENDIF


      IF (IERR.GT.0) CALL ABOR1('SUFPG1: ABOR1 CALLED')


!*       4. COMPUTE POSSIBLY REDUCED OUTPUT GAUSSIAN GRID
!           ---------------------------------------------

      IF (CFPFMT.EQ.'GAUSS'.OR.(CFPFMT.EQ.'MODEL'.AND..NOT.LELAM)) THEN
        DO JGL = 1, NLAT(1)/2
          NFPRGRI(NLAT(1)+1-JGL) = NFPRGRI(JGL)
        ENDDO
        CALL SUGAW(NULOUT,NFPQUAD,NLAT(1),RFPMU,DLFPMU,ZW)
        DO JGL = 1, NLAT(1)
          ZSQM2(JGL) = SQRT(1.-RFPMU(JGL)*RFPMU(JGL))
        ENDDO
        CALL SUNMEN(NFPMAX(1),NFPHTYP,NLAT(1),NFPRGRI,ZSQM2,1,NLAT(1),
     &              LFPOLE,NFPMEN,FPNLGINC)
      ENDIF


!*       5. (PRELIMINARY) TOTAL NUMBER OF OUTPUT POINTS
!           -------------------------------------------

      IF (CFPFMT.EQ.'GAUSS'.OR.(CFPFMT.EQ.'MODEL'.AND..NOT.LELAM)) THEN
        KFPRGP = 0
        DO JGL = 1, NLAT(1)
          KFPRGP = KFPRGP + NFPRGRI(JGL)
        ENDDO
        NFPSIZEG(1)=KFPRGP
      ELSE
        KFPRGP = NFPGP
      ENDIF


!*       6. PRINT OUT FINAL VALUES
!           ----------------------

      WRITE(UNIT=NULOUT,FMT='('' COMMON YOMFPG'')')
      WRITE(UNIT=NULOUT,FMT='('' NFPTTYP = '',
     &      I6,'' NFPHTYP = '',I6,'' NFPQUAD = '',I6,'' LFPOLE  = '',
     &      L2)') NFPTTYP, NFPHTYP, NFPQUAD, LFPOLE
      WRITE(UNIT=NULOUT,FMT='('' FPMUCEN = '',E13.7,'' FPLOCEN = '',
     &      E13.7,'' FPSTRET = '',E13.7,'' FPNLGINC = '',E13.7)') 
     &      FPMUCEN,FPLOCEN,FPSTRET,FPNLGINC
      IF (LOUTPUT.AND.NPRINTLEV.GE.1) THEN
        IF (CFPFMT.EQ.'GAUSS'.OR.
     &     (CFPFMT.EQ.'MODEL'.AND..NOT.LELAM)) THEN
          WRITE(UNIT=NULOUT,FMT='('' (J,NFPRGRI,NFPMEN) '')')
          WRITE(UNIT=NULOUT,FMT='(8(1X,''('',I4,I4,I4,'')''))')
     &        (J,NFPRGRI(J),NFPMEN(J),J = 1,NLAT(1))
        ENDIF
      ENDIF
      WRITE(UNIT=NULOUT,FMT='('' LFPMAP = '',L2, I6,'' NFPROTEQ = '',
     &      I2,'' NFPSOTRP = '',I2,'' NFPGIV0 = '',I2)') 
     &      LFPMAP,NMFPMAX,NFPROTEQ,NFPSOTRP,NFPGIV0
      WRITE(UNIT=NULOUT,FMT='('' FPLX = '',E13.7,'' FPLY = '',
     &      E13.7,'' FPLONR = '',E13.7,'' FPLATR = '',E13.7,
     &      '' FPLON0 = '',E13.7,'' FPLAT0 = '',E13.7,'' FPRPK = '',
     &      E13.7,'' FPBETA = '',E13.7)')
     &      FPLX, FPLY, FPLONR,FPLATR,FPLON0,FPLAT0,FPRPK,FPBETA

      WRITE(UNIT=NULOUT,FMT='('' (J, NFPMAX) '')')
      WRITE(UNIT=NULOUT,FMT='(10('' ('',I2,I5,'')''))')
     &      (J,NFPMAX(J), J = 1,NFPDOM)
      WRITE(UNIT=NULOUT,FMT='('' NMFPMAX = '',I6)') NMFPMAX

      WRITE(UNIT=NULOUT,FMT='('' NFPLEV  = '',I6)') NFPLEV
      IF (LOUTPUT.AND.NPRINTLEV.GE.1) THEN
        DO JLEV = 0,NFPLEV
          WRITE(UNIT=NULOUT,FMT = '('' FPVALH('',I2,'') = '',
     &        F12.6,''     FPVBH('',I2,'') = '',F12.10)')
     &        JLEV,FPVALH(JLEV),JLEV,FPVBH(JLEV)
        ENDDO
      ENDIF

!-----------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUFPG1
