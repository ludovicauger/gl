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

!-----------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEV
      USE YOMCT0   , ONLY : LMESSP   ,LALLOPR
      USE YOMOBA   , ONLY : ROBSAR   ,MOBPNT   ,MAPOMM
      USE YOMCMHDR , ONLY : NCMHLN   ,NCMBLN   ,NCMOTP   ,NCMNLV   ,
     &            NCMTLA   ,NCMTLO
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
      INTEGER, DIMENSION(JPMAXVAR) :: IFIELDS,INLEVS

      REAL  ZVALM(2),ZMODPH(0:NFLEV),ZMODPF(NFLEV),ZMODT(0:NFLEV)

      REAL, DIMENSION(JPMAXLAT) :: ZLATE,ZLON0E
      REAL, DIMENSION(JPMAXLEV,JPMAXVAR) :: ZA,ZB

      REAL,DIMENSION(:,:), ALLOCATABLE :: ZEGRID,ZIGRID,ZPRSFI
     &                                   ,ZVALH,ZCOMM
      REAL,DIMENSION(:), ALLOCATABLE :: ZPRSF0

      CHARACTER(LEN=7) :: CLFILE='errgrib'

!-----------------------------------------------------------------------

!        0.    INITIALIZE

!           0.1   INFORM

      WRITE(NULOUT,'('' *** IN GEFGER *'')')

!           0.2   INITIALIZE SOME PARAMETERS

      IPTEMP  = 130
      IPUWIND = 131
      IPVWIND = 132
      IPSPHUM = 133
      IPLNPS  = 152
      IPHIGHT = 156

!           0.3   INITIALIZE SOME LOGICAL PARAMETERS

      LLTEMP  = .FALSE.
      LLUWIND = .FALSE.
      LLVWIND = .FALSE.
      LLSPHUM = .FALSE.
      LLLNPS  = .FALSE.
      LLHIGHT = .FALSE.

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
        IF(IFIELDS(JVAR).EQ.IPTEMP ) THEN
          LLTEMP = .TRUE.
          IVTEMP = JVAR
          WRITE(NULOUT,'(1X,I4,'' TEMPERATURE AT '',I2,'' LEVELS '')')
     &          IFIELDS(JVAR),INLEVS(JVAR)
        ELSEIF(IFIELDS(JVAR).EQ.IPUWIND) THEN
          LLUWIND = .TRUE.
          IVUWIND = JVAR
          WRITE(NULOUT,'(1X,I4,'' U-COMPONENT AT '',I2,'' LEVELS '')')
     &          IFIELDS(JVAR),INLEVS(JVAR)
        ELSEIF(IFIELDS(JVAR).EQ.IPVWIND) THEN
          LLVWIND = .TRUE.
          IVVWIND = JVAR
          WRITE(NULOUT,'(1X,I4,'' V-COMPONENT AT '',I2,'' LEVELS '')')
     &          IFIELDS(JVAR),INLEVS(JVAR)
        ELSEIF(IFIELDS(JVAR).EQ.IPSPHUM) THEN
          LLSPHUM = .TRUE.
          IVSPHUM = JVAR
          WRITE(NULOUT,'(1X,I4,'' SPEC. HUM.  AT '',I2,'' LEVELS '')')
     &          IFIELDS(JVAR),INLEVS(JVAR)
        ELSEIF(IFIELDS(JVAR).EQ.IPLNPS ) THEN
          LLLNPS  = .TRUE.
          IVLNPS  = JVAR
          WRITE(NULOUT,'(1X,I4,'' LOG(PS)     AT '',I2,'' LEVELS '')')
     &          IFIELDS(JVAR),INLEVS(JVAR)
        ELSEIF(IFIELDS(JVAR).EQ.IPHIGHT) THEN
          LLHIGHT = .TRUE.
          IVHIGHT = JVAR
          WRITE(NULOUT,'(1X,I4,'' GEOP.HEIGHT AT '',I2,'' LEVELS '')')
     &          IFIELDS(JVAR),INLEVS(JVAR)
        ENDIF
      ENDDO

!           1.4   ALLOCATE ARRAY AND READ THE FORECAST ERRORS

      INPTE  = SUM(ILONE (1:INROWS))
      INFLDS = SUM(INLEVS(1:INVARS))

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

!           2.3   LOOP OVER ALL THE OBSERVATION SETS

      SET_LOOP: DO JSET = 1, NSETOT
!*
!           2.4   LOOP OVER ALL THE OBSERVATIONS

        OBS_LOOP: DO JOBS = 1, MLNSET(JSET)

!*          2.5   OBSERVATION LATITUDE/LONGITUDE (IN RADIANS)

          IABNOB = MABNOB(JOBS,JSET)
          ICURPO = MOBPNT(IABNOB)
          IOBTYP = INTREA(ROBSAR(ICURPO+NCMOTP))
          ZOBLAT = ROBSAR(ICURPO+NCMTLA)
          ZOBLON = ROBSAR(ICURPO+NCMTLO)

!*          2.6   INTERPOLATE FORECAST ERRORS IN THE HORIZONTAL

          CALL SUHIFCE(ZLON0E,ZLATE,INROWS,ILONE,ZOBLON,ZOBLAT,1,
     &                 INPTE,INFLDS,ZEGRID,ZIGRID)

!           2.7   PREPARE FOR INTERPOLATION IN THE VERTICAL
!                 -----------------------------------------

!*          2.8   MODEL SURFACE PRESSURE AT OBSERVATION LOCATION

          IF(IOBTYP.EQ.NSATEM) THEN
            ZMODPS = EXP(GSSP(MAPOMM(IABNOB)))
          ELSEIF(IOBTYP.EQ.NSCATT) THEN
            ZMODPS = EXP(GSCPS(MAPOMM(IABNOB)))
          ELSE
            ZMODPS = EXP(GOSP(MAPOMM(IABNOB)))
          ENDIF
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

!                 2.13.3.1  TOVS RADIANCES NOT WANTED

              IF(ICMVNM.EQ.NVNUMB(50)) THEN
                CYCLE DAT_LOOP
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

            ELSEIF(ICMVNM.EQ.NVNUMB(63) .AND. LLSPHUM) THEN
              IVAR = IVSPHUM
              LLVINT = .TRUE.

!              2.14.5 SURFACE PRESSURE

            ELSEIF(ICMVNM.EQ.NVNUMB(47)) THEN

!                 2.14.5.1 SURFACE PRESSURE: NO NEED TO INTERPOLATE

              IF(LLLNPS) THEN
                IVAR = IVLNPS
                LLVINT = .FALSE.

!                 2.14.5.2 SURFACE PRESSURE: CONVERT FROM HEIGHT

              ELSE
                IVAR = IVHIGHT
                LLVINT = .TRUE.
              ENDIF

!              2.14.6 GEOPOTENTIAL HEIGHT

            ELSEIF(ICMVNM.EQ.NVNUMB( 3) .AND. LLHIGHT) THEN
              IVAR = IVHIGHT
              LLVINT = .TRUE.

!              2.14.6 THICKNESS

            ELSEIF(ICMVNM.EQ.NVNUMB( 4) .AND. LLHIGHT) THEN
              IVAR = IVHIGHT
              LLVINT = .TRUE.
              INLEVM = 2
            ENDIF

!           2.15  ALLOCATE AND FILL ARRAYS

            IF(LLVINT) THEN
              ALLOCATE(ZVALH (1,0:INLEVS(IVAR)))
              ALLOCATE(ZPRSFI(1,  INLEVS(IVAR)))
              ALLOCATE(ZPRSF0(        INLEVM))
              IF (LALLOPR) THEN
                WRITE(NULOUT,9990) 'ZVALH   ',SIZE(ZVALH),SHAPE(ZVALH)
                WRITE(NULOUT,9990) 'ZPRSFI  ',SIZE(ZPRSFI),SHAPE(ZPRSFI)
                WRITE(NULOUT,9990) 'ZPRSF0  ',SIZE(ZPRSF0),SHAPE(ZPRSF0)
              ENDIF
              IFLDOFF = SUM(INLEVS(1:IVAR-1))
              DO JLEV=1,INLEVS(IVAR)
                ZPRSFI(1,JLEV) = ZA(JLEV,IVAR)
     &                         + ZMODPS*ZB(JLEV,IVAR)
                ZVALH (1,JLEV) = ZIGRID(1,JLEV+IFLDOFF)
              ENDDO
              ZVALH(1,0) = ZVALH(1,1)
              ZPRSF0(1) = ZCMPPP
              IF(INLEVM.EQ.2) ZPRSF0(2) = ZCMPRL

!*          2.16  INTERPOLATE FORECAST ERRORS IN THE VERTICAL

              CALL SUVIFCE(ZVALH,ZPRSFI,1,1,INLEVS(IVAR),
     &                     ZVALM,ZPRSF0,INLEVM)

!*          2.17  DEALLOCATE

              DEALLOCATE (ZVALH )
              DEALLOCATE (ZPRSFI)
              DEALLOCATE (ZPRSF0)
              IF (LALLOPR) THEN
                WRITE(NULOUT,9991) 'ZVALH   '
                WRITE(NULOUT,9991) 'ZPRSFI  '
                WRITE(NULOUT,9991) 'ZPRSF0  '
              ENDIF

!*          2.18  ALTERNATIVE ESTIMATE OF BACKGROUND ERRORS

            ELSE

!              2.18.1 SPECIFIC HUMIDITY WITH AID OF MODEL TEMPERATURE

              IF(ICMVNM.EQ.NVNUMB(63) .AND. .NOT.LLSPHUM) THEN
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
              ENDIF
            ENDIF

!*          2.19  CONVERT THE UNITS OF FORECAST ERROR

!*             2.19.1 HEIGHT TO GEOPOTENTIAL

            IF(ICMVNM.EQ.NVNUMB( 3) .OR. ICMVNM.EQ.NVNUMB( 4)) THEN
              DO J = 1, INLEVM
                ZVALM(J) = ZVALM(J)*RG
              ENDDO

!              2.19.2 HEIGHT TO GEOPOTENTIAL TO SURFACE PRESSURE

            ELSEIF(ICMVNM.EQ.NVNUMB(47) .AND. .NOT.LLLNPS) THEN
              DO J = 1, INLEVM
                ZVALM(J) = ZVALM(J)*RG*1.225
              ENDDO
            ENDIF

!           2.20  SURFACE PRESSURE FROM HORIZONTAL INTERPOLATION

            IF(ICMVNM.EQ.NVNUMB(47) .AND. LLLNPS) THEN
              IFLDOFF = SUM(INLEVS(1:IVAR-1))
              DO JLEV=1,INLEVS(IVAR)
                ZHELP = LOG(ZMODPS) + ZIGRID(1,JLEV+IFLDOFF)
                ZVALM(1) = ABS(EXP(ZHELP) - ZMODPS)
              ENDDO
            ENDIF

!*          2.21  INSERT THE INTERPOLATED BACKGROUND ERROR TO CMA

            IF(ICMVNM.EQ.NVNUMB( 4)) THEN
              ZEXP = ((LOG(ZCMPPP)-LOG(ZCMPRL))/LOG(2.0))**2
              ZFGER = ZVALM(1) + ZVALM(2)
     &              - 2*EXP(-ZEXP/2.0)*SQRT(ZVALM(1))*SQRT(ZVALM(2))
              ROBSAR(ILEV+NCMFGE) = ZFGER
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

 9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)      
 9991 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)      

!-----------------------------------------------------------------------

      RETURN
      END SUBROUTINE GEFGER
