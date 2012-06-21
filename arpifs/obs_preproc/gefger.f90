      SUBROUTINE GEFGER

!***  *GEFGER* - READ, DECODE AND INTERPOLATE FORECAST ERROR TO OBSERVATIONS

!     PURPOSE.
!     --------

!        READ, DECODE AND INTERPOLATE FORECAST ERROR TO OBSERVATION
!        LOCATIONS. THE FIRST-GUESS FORECAST ERROR FILE HAS BEEN
!        ARCHIVED BY MARS IN GRIB FORMAT. THE FILE IS READ AND DECODED
!        FOR USE WITHIN THE IFS. BOTH THE OLD OI ERROR FILES AS WELL AS
!        THE NEW CONJUGATE GRADIENT ERRORS CAN BE USED AS INPUT.

!**   INTERFACE .
!     ----------
!        *CALL* *GEFGER*

!        EXPLICIT ARGUMENTS:
!        -------------------

!        IMPLICIT ARGUMENTS:
!        -------------------

!     METHOD.
!     -------
!        FORECAST ERRORS FOR THE CURRENT ANALYSIS ARE ARCHIVED IN MARS.
!        THESE FIELDS  ARE READ IN AND ARE INTERPOLATED IN HORIZONTAL
!        AND VERTICAL TO THE OBSERVATION LOCATIONS.
!        IF THERE ARE NO ERRORS FOR CERTAIN VARIABLES (CURRENTLY IN OI
!        THERE IS NO ERROR FOR PS NOR Q), THEY ARE SPECIFIED.

!     EXTERNALS.
!     ----------
!        INQGRIB  - DETERMINE THE FORECAST ERROR GRID PARAMETERS
!        READGRIB - READ THE FORECAST ERRORS
!        SUHIFCE  - INTERPOLATE FORECAST ERRORS IN THE HORIZONTAL
!        SUVIFCE  - INTERPOLATE FORECAST ERRORS IN THE VERTICAL
!        GPPRE    - CALCULATE PRESSURE ON MODELS LEVELS

!     REFERENCE.
!     ----------

!        ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE IFS.

!     AUTHOR.
!     -------

!     HEIKKI JARVINEN   ECMWF   1/5/96

!     MODIFICATIONS.
!     --------------
!     Jean-Noel Thepaut Meteo-France 4/11/98 : use geographical coordinates
!                of the observation points to do the interpolations.

!-----------------------------------------------------------------------

      USE YOMDYN   , ONLY : NLOSP
      USE YOMDIM   , ONLY : NFLEV
      USE YOMCT0   , ONLY : LMESSP
      USE YOMOBA   , ONLY : ROBSAR   ,MOBPNT   ,MAPOMM
      USE YOMCMHDR , ONLY : NCMHLN   ,NCMBLN   ,NCMOTP   ,NCMNLV   ,
     &            NCMLAT   ,NCMLON
      USE YOMCMBDY , ONLY : NCMVNM   ,NCMVCO   ,NCMPPP   ,NCMPRL   ,
     &            NCMFGE
      USE YOMMVO   , ONLY : GOMT     ,GOSP     ,GSSP     ,GSCPS
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCST   , ONLY : RG       ,RV       ,RCPV     ,RETV     ,
     &            RCW      ,RCS      ,RLVTT    ,RLSTT    ,RTT      ,
     &            RALPW    ,RBETW    ,RGAMW    ,RALPS    ,RBETS    ,
     &            RGAMS    ,RALPD    ,RBETD    ,RGAMD
      USE YOMOBSET , ONLY : MLNSET   ,MABNOB   ,NSETOT
      USE YOMCOCTP , ONLY : NSATEM   ,NSCATT
      USE YOMANCS  , ONLY : RMDI     ,RDEGREES
      USE YOMVNMB  , ONLY : NVNUMB
      USE YOMGEM   , ONLY : VBH      ,VAH
      USE YOMMP    , ONLY : MYPROC
      USE YOMGRB   , ONLY : NGRBT    ,NGRBU    ,NGRBV    ,NGRBQ    ,
     &            NGRBLNSP ,NGRBGH   ,NGRBTBT

      IMPLICIT LOGICAL(L)

#include "fcobs.h"
#include "fcttrm.h"

      INTERFACE
#include "inqgrib.h"
#include "readgrib.h"
      END INTERFACE
      INTERFACE COLLECT
#include "int_collect.h"
#include "real_collect.h"
      END INTERFACE

!-----------------------------------------------------------------------

      PARAMETER (JPMAXLAT=500,JPMAXLEV=100,JPMAXVAR=20)

      INTEGER :: IDATE,ITIME,INROWS,INVARS,ILEVTYP
      INTEGER, DIMENSION(JPMAXLAT) :: ILONE
      INTEGER, DIMENSION(JPMAXVAR) :: IFIELDS,INLEVS,IFLDOFF

      REAL  ZVALM(2),ZMODPH(0:NFLEV),ZMODPF(NFLEV),ZMODT(0:NFLEV)
CEA  &     ,ZPRSF0(2)

      REAL, DIMENSION(JPMAXLAT) :: ZLATE,ZLON0E
      REAL, DIMENSION(JPMAXLEV,JPMAXVAR) :: ZA,ZB

      REAL,DIMENSION(:,:), ALLOCATABLE :: ZEGRID,ZIGRID,ZPRSFI
     &                                   ,ZVALH,ZCOMM

      CHARACTER(LEN=7) :: CLFILE='errgrib'

!-----------------------------------------------------------------------

!        0.    INITIALIZE

!           0.1   INFORM

      WRITE(NULOUT,'('' *** IN GEFGER *'')')

!           0.2   INITIALIZE SOME PARAMETERS

!           0.3   INITIALIZE SOME LOGICAL PARAMETERS

      LLTEMP  = .FALSE.
      LLUWIND = .FALSE.
      LLVWIND = .FALSE.
      LLQ = .FALSE.
      LLLNPS  = .FALSE.
      LLHIGHT = .FALSE.
      LLTRAD  = .FALSE.

!-----------------------------------------------------------------------

!        1.    GET THE FORECAST ERRORS

!           1.1   DETERMINE THE FORECAST ERROR GRID PARAMETERS

      IF(MYPROC.EQ.1) THEN
        CALL INQGRIB(CLFILE,IDATE,ITIME,INROWS,ILONE,ZLON0E,ZLATE,
     &               INVARS,IFIELDS,ILEVTYP,INLEVS,ZA,ZB)
      ENDIF

!           1.2   COMMUNICATE THE RESULT OF INQUIRY

      IF(LMESSP) THEN
        IDIM = 1 + SIZE(ILONE  ) + SIZE(ZLON0E) + SIZE(ZLATE)
     &       + 1 + SIZE(IFIELDS) + SIZE(INLEVS)

        ALLOCATE (ZCOMM(1,IDIM))
        WRITE(NULOUT,9990) 'ZCOMM   ',SIZE(ZCOMM   ),SHAPE(ZCOMM   )

        ZCOMM(:,:) = 0.
        IF(MYPROC.EQ.1) THEN
          IOFF = 0
          ZCOMM(1,IOFF+1) = INROWS
          IOFF = IOFF + 1
          ZCOMM(1,IOFF+1:IOFF+SIZE(ILONE)) = ILONE(:)
          IOFF = IOFF + SIZE(ILONE)
          ZCOMM(1,IOFF+1:IOFF+SIZE(ZLON0E)) = ZLON0E(:)
          IOFF = IOFF + SIZE(ZLON0E)
          ZCOMM(1,IOFF+1:IOFF+SIZE(ZLATE)) = ZLATE(:)
          IOFF = IOFF + SIZE(ZLATE)
          ZCOMM(1,IOFF+1) = INVARS
          IOFF = IOFF + 1
          ZCOMM(1,IOFF+1:IOFF+SIZE(IFIELDS)) = IFIELDS(:)
          IOFF = IOFF + SIZE(IFIELDS)
          ZCOMM(1,IOFF+1:IOFF+SIZE(INLEVS)) = INLEVS(:)
        ENDIF

        IDIM_OUT = 0
        IF(MYPROC.EQ.1) IDIM_OUT = SIZE(ZCOMM,DIM=2)
        CALL COLLECT(NULOUT,ZCOMM
     &              ,SIZE(ZCOMM,DIM=1),SIZE(ZCOMM,DIM=2)
     &              ,0,IDIM_OUT,-1)

        IOFF = 0
        INROWS = ZCOMM(1,IOFF+1)
        IOFF = IOFF + 1
        ILONE(:) = ZCOMM(1,IOFF+1:IOFF+SIZE(ILONE))
        IOFF = IOFF + SIZE(ILONE)
        ZLON0E(:) = ZCOMM(1,IOFF+1:IOFF+SIZE(ZLON0E))
        IOFF = IOFF + SIZE(ZLON0E)
        ZLATE(:) = ZCOMM(1,IOFF+1:IOFF+SIZE(ZLATE))
        IOFF = IOFF + SIZE(ZLATE)
        INVARS = ZCOMM(1,IOFF+1)
        IOFF = IOFF + 1
        IFIELDS(:) = ZCOMM(1,IOFF+1:IOFF+SIZE(IFIELDS))
        IOFF = IOFF + SIZE(IFIELDS)
        INLEVS(:) = ZCOMM(1,IOFF+1:IOFF+SIZE(INLEVS))
        DEALLOCATE (ZCOMM)
        WRITE(NULOUT,9991) 'ZCOMM    '
      ENDIF

!           1.3   SETUP LOGICAL PARAMETERS AND INFORM

      DO JVAR = 1, INVARS
        IFLDOFF(JVAR) = SUM(INLEVS(1:JVAR-1))
        IF(IFIELDS(JVAR).EQ.NGRBT ) THEN
          LLTEMP = .TRUE.
          IVTEMP = JVAR
          WRITE(NULOUT,'(1X,I4,'' TEMPERATURE AT '',I2,'' LEVELS '')')
     &          IFIELDS(JVAR),INLEVS(JVAR)
        ELSEIF(IFIELDS(JVAR).EQ.NGRBU) THEN
          LLUWIND = .TRUE.
          IVUWIND = JVAR
          WRITE(NULOUT,'(1X,I4,'' U-COMPONENT AT '',I2,'' LEVELS '')')
     &          IFIELDS(JVAR),INLEVS(JVAR)
        ELSEIF(IFIELDS(JVAR).EQ.NGRBV) THEN
          LLVWIND = .TRUE.
          IVVWIND = JVAR
          WRITE(NULOUT,'(1X,I4,'' V-COMPONENT AT '',I2,'' LEVELS '')')
     &          IFIELDS(JVAR),INLEVS(JVAR)
        ELSEIF(IFIELDS(JVAR).EQ.NGRBQ) THEN
          LLQ = .TRUE.
          IVQ = JVAR
          WRITE(NULOUT,'(1X,I4,'' SPEC. HUM.  AT '',I2,'' LEVELS '')')
     &          IFIELDS(JVAR),INLEVS(JVAR)
        ELSEIF(IFIELDS(JVAR).EQ.NGRBLNSP ) THEN
          LLLNPS  = .TRUE.
          IVLNPS  = JVAR
          WRITE(NULOUT,'(1X,I4,'' LOG(PS)     AT '',I2,'' LEVELS '')')
     &          IFIELDS(JVAR),INLEVS(JVAR)
        ELSEIF(IFIELDS(JVAR).EQ.NGRBGH) THEN
          LLHIGHT = .TRUE.
          IVGH = JVAR
          WRITE(NULOUT,'(1X,I4,'' GEOP.HEIGHT AT '',I2,'' LEVELS '')')
     &          IFIELDS(JVAR),INLEVS(JVAR)
          WRITE(NULOUT,*) ' H-ZA: ',ZA(1:INLEVS(JVAR),JVAR)
          WRITE(NULOUT,*) ' H-ZB: ',ZB(1:INLEVS(JVAR),JVAR)
        ELSEIF(IFIELDS(JVAR).EQ.NGRBTBT) THEN
          LLTRAD = .TRUE.
          IVTRAD = JVAR
          WRITE(NULOUT,'(1X,I4,'' TOVS RAD    AT '',I2,'' LEVELS '')')
     &          IFIELDS(JVAR),INLEVS(JVAR)
          WRITE(NULOUT,*) ' R-ZA: ',ZA(1:INLEVS(JVAR),JVAR)
          WRITE(NULOUT,*) ' R-ZB: ',ZB(1:INLEVS(JVAR),JVAR)
        ENDIF
      ENDDO
      call flush(NULOUT)

!           1.4   ALLOCATE ARRAY AND READ THE FORECAST ERRORS

      INPTE  = SUM(ILONE (1:INROWS))
      INFLDS = SUM(INLEVS(1:INVARS))
      INLEVMX=MAXVAL(INLEVS(1:INVARS))

      ALLOCATE (ZEGRID(INPTE,INFLDS))
      WRITE(NULOUT,9990) 'ZEGRID   ',SIZE(ZEGRID   ),SHAPE(ZEGRID   )

      IF(MYPROC.EQ.1) THEN
        CALL READGRIB(CLFILE,INVARS,IFIELDS,INLEVS,ZA,ZB,ZEGRID)
      ENDIF

!           1.5   COMMUNICATE ERROR FIELDS

      IF(LMESSP) THEN
        INFLDS_OUT = 0
        IF(MYPROC.EQ.1) INFLDS_OUT = INFLDS
        CALL COLLECT(NULOUT,ZEGRID,INPTE,INFLDS,0,INFLDS_OUT,-1)

        IPMAXVAR = 0
        IF(MYPROC.EQ.1) IPMAXVAR = JPMAXVAR
        CALL COLLECT(NULOUT,ZA,JPMAXLEV,JPMAXVAR,0,IPMAXVAR,-1)

        IPMAXVAR = 0
        IF(MYPROC.EQ.1) IPMAXVAR = JPMAXVAR
        CALL COLLECT(NULOUT,ZB,JPMAXLEV,JPMAXVAR,0,IPMAXVAR,-1)
      ENDIF

!-----------------------------------------------------------------------

!        2.    PERFORM INTERPOLATION, CURRENTLY DATUM BY DATUM

!           2.1   PREPARE FOR INTERPOLATION IN THE HORIZONTAL
!                 -------------------------------------------

!           2.2   NUMBER OF POINTS IN THE HORIZONTAL

      ALLOCATE (ZIGRID(1,INFLDS))
      WRITE(NULOUT,9990) 'ZIGRID   ',SIZE(ZIGRID   ),SHAPE(ZIGRID   )
      ALLOCATE(ZVALH(1,0:INLEVMX))
      WRITE(NULOUT,9990) 'ZVALH    ',SIZE(ZVALH    ),SHAPE(ZVALH    )
      ALLOCATE(ZPRSFI(1,0:INLEVMX))
      WRITE(NULOUT,9990) 'ZPRSFI   ',SIZE(ZPRSFI   ),SHAPE(ZPRSFI   )

!           2.3   LOOP OVER ALL THE OBSERVATION SETS

      SET_LOOP: DO JSET = 1, NSETOT
!*
!           2.4   LOOP OVER ALL THE OBSERVATIONS

        OBS_LOOP: DO JOBS = 1, MLNSET(JSET)

!*          2.5   OBSERVATION LATITUDE/LONGITUDE (IN RADIANS)

          IABNOB = MABNOB(JOBS,JSET)
          ICURPO = MOBPNT(IABNOB)
          IOBTYP = INTREA(ROBSAR(ICURPO+NCMOTP))
          ZOBLAT = ROBSAR(ICURPO+NCMLAT)
          ZOBLON = ROBSAR(ICURPO+NCMLON)

!*          2.6   INTERPOLATE FORECAST ERRORS IN THE HORIZONTAL

          CALL SUHIFCE(ZLON0E,ZLATE,INROWS,ILONE,ZOBLON,ZOBLAT,1,
     &                 INPTE,INFLDS,ZEGRID,ZIGRID)

!           2.7   PREPARE FOR INTERPOLATION IN THE VERTICAL
!                 -----------------------------------------

!*          2.8   MODEL SURFACE PRESSURE AT OBSERVATION LOCATION

          IF(IOBTYP.EQ.NSATEM) THEN
            ZMODPS = GSSP(MAPOMM(IABNOB))
          ELSEIF(IOBTYP.EQ.NSCATT) THEN
            ZMODPS = GSCPS(MAPOMM(IABNOB))
          ELSE
            ZMODPS = GOSP(MAPOMM(IABNOB))
          ENDIF
          IF(NLOSP.NE.1) ZMODPS=EXP(ZMODPS)
!*
!           2.9   INITIALIZE VARIABLE LOOP PARAMETERS

          INLV = INTREA(ROBSAR(ICURPO+NCMNLV))
          IPOS = ICURPO + INTREA(ROBSAR(ICURPO+NCMHLN))
          IBLN = INTREA(ROBSAR(ICURPO+NCMBLN))
!*
!           2.10  LOOP OVER ALL THE VARIABLES

          DAT_LOOP: DO JNLV = 1, INLV
            ILEV = IPOS+(JNLV-1)*IBLN
            LLVINT = .FALSE.
            INLEVM = 1
            ZVALM(1) = RMDI
            ZVALM(2) = RMDI

!           2.11  VARIABLE NAME

            ICMVNM = INTREA(ROBSAR(ILEV+NCMVNM))

!           2.12  TYPE OF VERTICAL COORDINATE AND ITS VALUE

            ICMVCO = INTREA(ROBSAR(ILEV+NCMVCO))
            ZCMPPP = ROBSAR(ILEV+NCMPPP)
            ZCMPRL = ROBSAR(ILEV+NCMPRL)

!           2.13  TEST FOR VERTICAL COORDINATE

!              2.13.1  PRESSURE  AS A VERTICAL COORDINATE IS ALL RIGHT

            IF(ICMVCO.EQ.1) THEN
              IF(ZCMPPP.EQ.RMDI) CYCLE DAT_LOOP

!              2.13.2  HEIGHT AS A VERTICAL COORDINATE

            ELSEIF(ICMVCO.EQ.2) THEN

!                 2.13.2.1  SFC PRESSURE. USE MODEL SFC PRESSURE.

              IF(ICMVNM.EQ.NVNUMB(47)) THEN
                ZCMPPP = ZMODPS
                ICMVCO = 1
              ENDIF

!              2.13.3  TOVS CHANNEL AS A VERTICAL COORDINATE

            ELSEIF(ICMVCO.EQ.3) THEN

!                 2.13.3.1  NO VERTICAL INTERPOLATION WILL BE REQUIRED

              IF(ICMVNM.EQ.NVNUMB(50)) THEN
                ICMCH  = INTREA(ZCMPPP)
                ICMVCO = 1
              ENDIF

!              2.13.4  SCATT CHANNEL AS A VERTICAL COORDINATE

            ELSEIF(ICMVCO.EQ.4) THEN

!                 2.13.4.1  SCATT WINDS. USE MODEL SFC PRESSURE.

              IF(ICMVNM.EQ.NVNUMB(61) .OR. ICMVNM.EQ.NVNUMB(62)) THEN
                ZCMPPP = ZMODPS
                ICMVCO = 1
              ENDIF
            ENDIF

!              2.13.5  THE REST SHOULD BE IN PRESSURE COORDINATE

            IF(ICMVCO.NE.1) THEN
              WRITE(NULOUT,'('' *** UNEXPECTED VERTICAL COORDINATE'',
     &              '' IN  GEFGER: '', 3(I3,1X),F9.2)')
     &                 IOBTYP,ICMVNM,ICMVCO,ZCMPPP
              CYCLE DAT_LOOP
            ENDIF

!           2.14  SELECT VARIABLE TO BE INTERPOLATED

!              2.14.1  TEMPERATURE

            IF((ICMVNM.EQ.NVNUMB( 8) .OR. ICMVNM.EQ.NVNUMB(10) .OR.
     &          ICMVNM.EQ.NVNUMB(12)) .AND. LLTEMP) THEN
              IVAR = IVTEMP
              LLVINT = .TRUE.

!              2.14.2  U-COMPONENT

            ELSEIF((ICMVNM.EQ.NVNUMB( 1) .OR. ICMVNM.EQ.NVNUMB(56) .OR.
     &          ICMVNM.EQ.NVNUMB(62)) .AND. LLUWIND) THEN
              IVAR = IVUWIND
              LLVINT = .TRUE.

!              2.14.3  V-COMPONENT

            ELSEIF((ICMVNM.EQ.NVNUMB( 2) .OR. ICMVNM.EQ.NVNUMB(57) .OR.
     &          ICMVNM.EQ.NVNUMB(61)) .AND. LLVWIND) THEN
              IVAR = IVVWIND
              LLVINT = .TRUE.

!              2.14.4 SPECIFIC HUMIDITY

            ELSEIF(ICMVNM.EQ.NVNUMB(63) .AND. LLQ) THEN
              IVAR = IVQ
              LLVINT = .TRUE.

!              2.14.5 SURFACE PRESSURE

            ELSEIF(ICMVNM.EQ.NVNUMB(47)) THEN

!                 2.14.5.1 SURFACE PRESSURE: NO NEED TO INTERPOLATE

              IF(LLLNPS) THEN
                IVAR = IVLNPS
                LLVINT = .FALSE.

!                 2.14.5.2 SURFACE PRESSURE: CONVERT FROM HEIGHT

              ELSE
                IVAR = IVGH
                LLVINT = .TRUE.
              ENDIF

!              2.14.6 GEOPOTENTIAL HEIGHT

            ELSEIF(ICMVNM.EQ.NVNUMB( 3) .AND. LLHIGHT) THEN
              IVAR = IVGH
              LLVINT = .TRUE.

!              2.14.6 THICKNESS

            ELSEIF(ICMVNM.EQ.NVNUMB( 4) .AND. LLHIGHT) THEN
              IVAR = IVGH
              LLVINT = .TRUE.
              INLEVM = 2

!              2.14.7 TOVS RADIANCES

            ELSEIF(ICMVNM.EQ.NVNUMB(50) .AND. LLTRAD) THEN
              IVAR = IVTRAD
              LLVINT = .FALSE.
            ENDIF

!           2.15  ALLOCATE AND FILL ARRAYS

            ILEVB=-1
            ILEVB2=-1
            IF(LLVINT) THEN
              DO JLEV=1,INLEVS(IVAR)
                ZPRSFI(1,JLEV) = ZA(JLEV,IVAR)
     &                         + ZMODPS*ZB(JLEV,IVAR)
                ZVALH (1,JLEV) = ZIGRID(1,JLEV+IFLDOFF(IVAR))
                IF(ZPRSFI(1,JLEV).GT.ZCMPPP .AND.
     &             ILEVB.EQ.-1                     ) ILEVB=JLEV
                IF(INLEVM.EQ.2) THEN
                  IF(ZPRSFI(1,JLEV).GT.ZCMPRL .AND.
     &               ILEVB2.EQ.-1                  ) ILEVB2=JLEV
                ENDIF
              ENDDO
              ZVALH(1,0) = ZVALH(1,1)
              ZPRSFI(1,0) = 0.

!*          2.16  INTERPOLATE FORECAST ERRORS IN THE VERTICAL

              IF(ILEVB.EQ.-1) THEN
                ZVALM(1)=ZVALH (1,INLEVS(IVAR))
              ELSE
                ILEVA=ILEVB-1
                ZW=(ZPRSFI(1,ILEVB)-ZCMPPP)
     &            /(ZPRSFI(1,ILEVB)-ZPRSFI(1,ILEVA))
                ZVALM(1)=ZVALH(1,ILEVB)
     &               +ZW*(ZVALH(1,ILEVA)-ZVALH(1,ILEVB))
              ENDIF

              IF(INLEVM.EQ.2) THEN
                IF(ILEVB2.EQ.-1) THEN
                  ZVALM(2)=ZVALH (1,INLEVS(IVAR))
                ELSE
                  ILEVA2=ILEVB2-1
                  ZW=(ZPRSFI(1,ILEVB2)-ZCMPRL)
     &              /(ZPRSFI(1,ILEVB2)-ZPRSFI(1,ILEVA2))
                  ZVALM(2)=ZVALH(1,ILEVB2)
     &                 +ZW*(ZVALH(1,ILEVA2)-ZVALH(1,ILEVB2))
                ENDIF
              ENDIF

CEA           ZPRSF0(1) = ZCMPPP
CEA           IF(INLEVM.EQ.2) ZPRSF0(2) = ZCMPRL
CEA           CALL SUVIFCE(ZVALH,ZPRSFI(1,1),1,1,INLEVS(IVAR),
CEA  &                     ZVALM,ZPRSF0,INLEVM)

!*          2.18  ALTERNATIVE ESTIMATE OF BACKGROUND ERRORS

            ELSE

!              2.18.1 SPECIFIC HUMIDITY WITH AID OF MODEL TEMPERATURE

              IF(ICMVNM.EQ.NVNUMB(63) .AND. .NOT.LLQ) THEN
                IF(ZCMPPP.NE.RMDI) THEN

!                 2.18.1.1   CALCULATE PRESSURE ON MODELS LEVELS

                  ZMODPH(NFLEV) = ZMODPS
                  CALL GPPRE(1,1,1,NFLEV,VAH,VBH,ZMODPH,ZMODPF)

!*                2.18.1.2 INTERPOLATE MODEL TEMPERATURE IN THE VERTICAL

                  DO JLEV=1, NFLEV
                    ZMODT(JLEV) = GOMT(JLEV,MAPOMM(IABNOB))
                  ENDDO
                  ZMODT(0) = ZMODT(1)
                  CALL SUVIFCE(ZMODT,ZMODPF,1,1,NFLEV,ZTTT,ZCMPPP,1)

!*                2.18.1.3 CALCULATE SATURATION Q

                  ZESOP = ES(ZTTT)/ZCMPPP
                  ZQS   = FOQS(ZESOP)
                  IF(ABS(ZOBLAT*RDEGREES) .GE. 30.0) THEN
                    ZVALM(1) = ZQS*0.10
                  ELSE
                    ZVALM(1) = ZQS*0.15
                  ENDIF
                ELSE
                  ZVALM(1) = RMDI
                ENDIF

!              2.18.2 RELATIVE HUMIDITY ERROR IS JUST A SIMPLE CONSTANT

              ELSEIF(ICMVNM.EQ.NVNUMB(5) .OR. ICMVNM.EQ.NVNUMB(7)) THEN
                IF(ABS(ZOBLAT*RDEGREES) .GE. 30.0) THEN
                  ZVALM(1) = 0.10
                ELSE
                  ZVALM(1) = 0.15
                ENDIF

!              2.18.3 TOVS BRIGHTNESS TEMPERATURE
!                     CHECK THAT THE CHANNEL NUMBER IS THERE

              ELSEIF(ICMVNM.EQ.NVNUMB(50)) THEN
                ITLEV=0
                DO JLEV=1,INLEVS(IVAR)
                  ICH=NINT(ZA(JLEV,IVAR))
                  IF(ICH.EQ.ICMCH) ITLEV=JLEV
                ENDDO
                IF(ITLEV.NE.0) ZVALM(1) = ZIGRID(1,ITLEV+IFLDOFF(IVAR))
              ENDIF
            ENDIF

!*          2.19  CONVERT THE UNITS OF FORECAST ERROR

!*             2.19.1 HEIGHT TO GEOPOTENTIAL

            IF(ICMVNM.EQ.NVNUMB( 3) .OR. ICMVNM.EQ.NVNUMB( 4)) THEN
              ZVALM(1) = ZVALM(1)*RG
              IF(INLEVM.EQ.2) ZVALM(2) = ZVALM(2)*RG

!              2.19.2 HEIGHT TO GEOPOTENTIAL TO SURFACE PRESSURE

            ELSEIF(ICMVNM.EQ.NVNUMB(47) .AND. .NOT.LLLNPS) THEN
              ZVALM(1) = ZVALM(1)*RG*1.225
            ENDIF

!           2.20  SURFACE PRESSURE FROM HORIZONTAL INTERPOLATION

            IF(ICMVNM.EQ.NVNUMB(47) .AND. LLLNPS) THEN
              ZVALM(1) = ZMODPS*ZIGRID(1,1+IFLDOFF(IVAR))
            ENDIF

!*          2.21  INSERT THE INTERPOLATED BACKGROUND ERROR TO CMA

            IF(ICMVNM.EQ.NVNUMB( 4)) THEN
              ZEXP = ((LOG(ZCMPPP)-LOG(ZCMPRL))/LOG(2.0))**2
              ZFGER = ZVALM(1)*ZVALM(1) + ZVALM(2)*ZVALM(2)
     &              - 2*EXP(-ZEXP/2.0)*ZVALM(1)*ZVALM(2)
              ROBSAR(ILEV+NCMFGE) = SQRT(ZFGER)
            ELSE
              ROBSAR(ILEV+NCMFGE) = ZVALM(1)
            ENDIF

!*          2.22  CLOSE THE LOOPS

          ENDDO DAT_LOOP
        ENDDO OBS_LOOP
      ENDDO SET_LOOP

!*          2.23  RELEASE THE SPACE

      DEALLOCATE (ZIGRID)
      WRITE(NULOUT,9991) 'ZIGRID   '
      DEALLOCATE (ZEGRID)
      WRITE(NULOUT,9991) 'ZEGRID   '
      DEALLOCATE (ZVALH )
      WRITE(NULOUT,9991) 'ZVALH    '
      DEALLOCATE (ZPRSFI)
      WRITE(NULOUT,9991) 'ZPRSFI   '

 9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)      
 9991 FORMAT(1X,'ARRAY ',A10,' DEALLOCATED ')      

!-----------------------------------------------------------------------

      RETURN
      END SUBROUTINE GEFGER
