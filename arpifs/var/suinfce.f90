      SUBROUTINE SUINFCE (PFIELD)
#ifdef DOC

!**** *SUINFCE*  - Initializes the first guess error.
!****            - ECMWF version.

!     Purpose.
!     --------
!           Initializes the first guess error.
!           - ECMWF version.

!**   Interface.
!     ----------
!        CALL SUINFCE (PFIELD)

!        Explicit arguments :
!        --------------------
!            PFIELD - first guess pressure field.

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        Errors are read, interpolated and modified.
!        Errors for specific humidity are calculated assuming a
!        simple error in relative humidity.

!     Externals.
!     ----------   
!                  INQGRIB -Determine forecast error grid parameters
!                  READGRIB-Read the forecast errors
!                  SUHICEE -interpolate the errors in the horizontal
!                  SUVIFCE -interpolate the errors to model levels
!                  SUMDFCE -Calculate horizontal pattern of bg error
!                  SUPRFFCE-Calculate global mean profile of bg error
!                  STEPO  - transform the first guess to grid points and
!                           compute forecast errors for specific humidity

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mike Fisher ECMWF

!     Modifications.
!     --------------
!        Original   : 96-04-17
!        L.Isaksen  : 96-05-05  Adapted for Message Passing
!        Mike Fisher: 96-08-01  Introduced LRDQERR and L3DBGERR
!        E. Holm    : 97-11-28  Included ozone
!        E.Andersson: 99-08-18  Use yomgrb grib codes
!-----------------------------------------------------------------------
#endif
      USE YOMLEG   , ONLY : RMU
      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGSAL   ,NDGEN    ,
     &            NDGENL   ,NDLON    ,NFLEVG   ,NPROMA   ,LSPO3
      USE YOMDYN   , ONLY : NLOSP
      USE YOMCT0   , ONLY : NTASKS   ,LMLTSK   ,LMESSP
      USE YOMLUN   , ONLY : NULOUT
      USE YOMJG    , ONLY : LIOFCE   ,L3DBGERR ,LCFCE    ,LFACHR   ,
     &            LRDQERR  ,LSTABAL  ,NFCEMVO  ,NFCEMU   ,NFCEMTU  ,
     &            NFCEMD   ,FCEMN    ,CIOFCE   ,NIOFCE   ,NOFCEF   ,
     &            NPCKFFCE ,NEXPBFCE ,FCEMNPU  ,NFCEMO3
      USE YOMCT3   , ONLY : NSTEP    ,NSPLI
      USE YOMIOS   , ONLY : LTRACEIO
      USE YOMGEM   , ONLY : NLOEN    ,NSTAGP   ,VBH      ,VAH      ,
     &            NGPTOT   ,NBDYSZ
      USE YOMFCEB  , ONLY : NLENFCEB ,NFCEBVO  ,NFCEBZ   ,NFCEBQ   ,
     &            NFCEBTU  ,NFCEBD   ,NFCEBO3  ,NFCEBSPU ,FCEBUF   ,
     &            NSTAFCEB
      USE YOMSC2   , ONLY : NSLBCT   ,NSTABUF  ,NCIST    ,NCIEND   ,
     &            NSLBR
      USE YOMCST   , ONLY : RPI      ,RG
      USE YOMMP    , ONLY : MYPROC
      USE YOMGC    , ONLY : GELAM    ,GELAT
      USE YOMGRB   , ONLY : NGRBVO   ,NGRBU    ,NGRBGH   ,NGRBT    ,
     &            NGRBLNSP ,NGRBQ    ,NGRB21   ,NGRB22   ,NGRB23   ,
     &            NGRBO3

      IMPLICIT LOGICAL(L)
      PARAMETER (JPMAXLAT=500,JPMAXLEV=100,JPMAXVAR=20)
      REAL, INTENT(IN) :: PFIELD(NBDYSZ)

      INTEGER IDATE, ITIME, INROWS, INVARS, ILEVTYP
      INTEGER ILONE(JPMAXLAT)
      INTEGER IFIELDS(JPMAXVAR), INLEVS(JPMAXVAR)

      REAL ZLATE(JPMAXLAT), ZLON0E(JPMAXLAT)
      REAL ZA(JPMAXLEV,JPMAXVAR), ZB(JPMAXLEV,JPMAXVAR)

      REAL, ALLOCATABLE :: ZEGRID(:,:), ZIGRID(:,:), ZPRSFI(:,:)
      REAL, ALLOCATABLE :: ZVALH(:,:), ZVALM(:,:)
      REAL, ALLOCATABLE :: ZPRSHO(:,:), ZPRSFO(:,:)
      REAL, ALLOCATABLE :: ZLATM(:), ZLONM(:)

      REAL ZFCE(NPROMA,NOFCEF)
      REAL , DIMENSION(10) :: ZXT=(/
     &     0.667,0.714,0.833,1.00,1.00,1.00,1.00,1.00,1.00,1.00/)

      CHARACTER (7) :: CLFILE='errgrib'

      INTERFACE
#include "sc2rdg.h"
#include "sc2wrg.h"
#include "inqgrib.h"
#include "readgrib.h"
      END INTERFACE

!     ------------------------------------------------------------------

!       0.    Only IOMASTER READS the files, the other PE's get the
!             data via message passing

      IOMASTER=1
      IF (MYPROC.EQ.IOMASTER) THEN
!       1.    Determine the forecast grid parameters

        CALL INQGRIB(CLFILE,IDATE,ITIME,INROWS,ILONE,ZLON0E,ZLATE,
     &               INVARS,IFIELDS,ILEVTYP,INLEVS,ZA,ZB)

      ENDIF
      CALL COMMFCE1(IDATE,ITIME,INROWS,INVARS,ILEVTYP,ILONE,IFIELDS,
     &              INLEVS,ZLON0E,ZLATE,ZA,ZB,JPMAXLAT,JPMAXVAR,
     &              JPMAXLEV)

!       1.5   Test which fields are in the file

      LLVORT = .FALSE.
      LLU    = .FALSE.
      LLHGT  = .FALSE.
      LLTEMP = .FALSE.
      LLLNSP = .FALSE.
      LLQ    = .FALSE.
      LLTU   = .FALSE.
      LLLNSPU= .FALSE.
      LLDIV  = .FALSE.
      LLO3   = .FALSE.

      DO JVAR=1,INVARS
        LLVORT = LLVORT .OR. (IFIELDS(JVAR).EQ.NGRBVO)
        LLU    = LLU    .OR. (IFIELDS(JVAR).EQ.NGRBU)
        LLHGT  = LLHGT  .OR. (IFIELDS(JVAR).EQ.NGRBGH)
        LLTEMP = LLTEMP .OR. (IFIELDS(JVAR).EQ.NGRBT)
        LLLNSP = LLLNSP .OR. (IFIELDS(JVAR).EQ.NGRBLNSP)
        LLQ    = LLQ    .OR. (IFIELDS(JVAR).EQ.NGRBQ)
        LLO3   = LLO3   .OR. (IFIELDS(JVAR).EQ.NGRBO3)
        LLTU   = LLTU   .OR. (IFIELDS(JVAR).EQ.NGRB21)
        LLLNSPU= LLLNSPU.OR. (IFIELDS(JVAR).EQ.NGRB22)
        LLDIV  = LLDIV  .OR. (IFIELDS(JVAR).EQ.NGRB23)
      ENDDO

      IF (LSTABAL) THEN
        IF (.NOT.(LLU.OR.LLVORT )) THEN
          WRITE (NULOUT,
     &     '('' BACKGROUND ERROR FILE MUST CONTAIN '''    //
     &     ''' WIND OR VORTICITY'')')
          CALL ABOR1 ('MISSING BACKGROUND ERROR FIELDS')
        ENDIF
      ELSE
        IF (.NOT.( (LLU.OR.LLVORT).AND.LLHGT )) THEN
          WRITE (NULOUT,
     &     '('' BACKGROUND ERROR FILE MUST CONTAIN '''    //
     &      ''' WIND OR VORTICITY, AND HEIGHT'')')
          CALL ABOR1 ('MISSING BACKGROUND ERROR FIELDS')
        ENDIF
      ENDIF

      INPTE = SUM(ILONE(1:INROWS))
      INFLDS = SUM(INLEVS(1:INVARS))

      ALLOCATE (ZEGRID(INPTE,INFLDS))

      IF (MYPROC.EQ.IOMASTER) THEN

!       2.    Read the forecast errors

        CALL READGRIB(CLFILE,INVARS,IFIELDS,INLEVS,ZA,ZB,ZEGRID)

      ENDIF
      CALL COMMFCE2(ZEGRID,INPTE,INFLDS)

!     2.6   INCREASE BACKGROUND ERRORS IN TROPICAL AREAS ACCORDING TO HR

      IF (L3DBGERR .AND. LFACHR) THEN
        IOFF = 0
        DO JVAR=1,INVARS
          DO JLEV=1,INLEVS(JVAR)
            IOFF = IOFF+1
            IF (IFIELDS(JVAR).NE.NGRBQ) THEN
              I = 0
              DO JLAT=1,INROWS
                ZLAT=ABS(ZLATE(JLAT))
                Z10DEG=RPI/18.
                ILAT=INT(ZLAT/Z10DEG)
                IX=ILAT+1
                ZDX=ZLAT/Z10DEG-ILAT
                ZFACHR=ZXT(6)/( ZXT(IX)+ZDX*(ZXT(IX+1)-ZXT(IX)) )

                DO JLON=1,ILONE(JLAT)
                  I = I+1
                  ZEGRID(I,IOFF) = ZEGRID(I,IOFF)*ZFACHR
                ENDDO
              ENDDO
            ENDIF
          ENDDO
        ENDDO
      ENDIF

!     3.    Interpolate in the horizontal

      IF (LMESSP) THEN
        INPTM = NGPTOT
      ELSE
        INPTM = SUM(NLOEN(1:NDGL))
      ENDIF

      ALLOCATE (ZLATM(INPTM),ZLONM(INPTM),ZIGRID(INPTM,INFLDS))

      IF (LMESSP) THEN
        DO J=1,NGPTOT
          ZLONM(J)=GELAM(J)
          ZLATM(J)=GELAT(J)
        ENDDO
      ELSE
        J=0
        DO  JLAT=1,NDGL
          DO JLON=1,NLOEN(JLAT)
            J = J+1
            ZLONM(J) = REAL(JLON-1)*2.*RPI/REAL(NLOEN(JLAT))
            ZLATM(J) = ASIN(RMU(JLAT))
          ENDDO
        ENDDO
      ENDIF

      CALL SUHIFCE(ZLON0E,ZLATE,INROWS,ILONE,ZLONM,ZLATM,INPTM,
     &             INPTE,INFLDS,ZEGRID,ZIGRID)

      DEALLOCATE (ZEGRID,ZLONM,ZLATM)

!     4.    Prepare the forecast error buffer

      IF (LSTABAL) THEN
        NFCEBVO   = 0
        NFCEBD    = NFLEVG
        NFCEBQ    = NFLEVG*2
        NFCEBTU   = NFLEVG*3
        NFCEBSPU  = NFLEVG*4
        IF (LSPO3) THEN
          NFCEBO3 = NFLEVG*4+1
        ELSE
          NFCEBO3 = HUGE(1)
        ENDIF
        NFCEBZ    = HUGE(1)
      ELSE
        NFCEBVO   = 0
        NFCEBZ    = NFLEVG
        NFCEBQ    = NFLEVG*2
        NFCEBD    = HUGE(1)
        NFCEBTU   = HUGE(1)
        NFCEBSPU  = HUGE(1)
      ENDIF

      IF(LIOFCE) THEN
        IF(LMLTSK) THEN
          IUSERS = NTASKS+1
        ELSE
          IUSERS = 1
        ENDIF
        IMAXRECS = NDGEN-NDGSA+1
        CALL MIOOPEN(CIOFCE,NIOFCE,'RAW',IMAXRECS,IUSERS,LTRACEIO,
     &       .TRUE.)
        IREADS=0
        IDUM=1
        CALL MIOBUFR(NIOFCE,IDUM,ZDUM,ZDUM,IDUM)
        CALL MIOSREC(NIOFCE,IREADS,0,IMAXRECS,0,0)
      ELSE
        ALLOCATE(NSTAFCEB(NDGSA:NDGEN))
        WRITE(NULOUT,9990) 'NSTAFCEB ',SIZE(NSTAFCEB),SHAPE(NSTAFCEB)
        DO JGL = NDGSAL,NDGENL
          NSTAFCEB(JGL) = -999
        ENDDO
        ISUMMEN = 0
        DO JJPCT = NDGSAL,NSLBR
          NSTAFCEB(JJPCT) = ISUMMEN * NOFCEF 
          IF( .NOT.LMESSP )THEN
            IGL1 = NSLBCT(1,JJPCT)
            IGL2 = NSLBCT(2,JJPCT)
            IST  = NSTABUF(IGL1) + 1
            IEND = NSTABUF(IGL2) + NLOEN(IGL2)
            ILEN = IEND - IST + 1
            ILEN = (ILEN + NPCKFFCE - 1)/NPCKFFCE
            ISUMMEN = ISUMMEN + ILEN
          ENDIF
        ENDDO
        IF( LMESSP )THEN
          NLENFCEB = NGPTOT  * NOFCEF
        ELSE
          NLENFCEB = ISUMMEN * NOFCEF
        ENDIF
        ALLOCATE(FCEBUF(NLENFCEB))
        WRITE(NULOUT,9990) 'FCEBUF   ',SIZE(FCEBUF ),SHAPE(FCEBUF )
      ENDIF

!*    5.     Interpolate forecast error variances in the vertical and
!            store in the forecast error buffer

      IF (LMESSP) THEN
        ALLOCATE (ZVALM (NPROMA,NFLEVG))
        ALLOCATE (ZPRSFO(NPROMA,NFLEVG))
        ALLOCATE (ZPRSHO(NPROMA,0:NFLEVG))
      ELSE
        ALLOCATE (ZVALM (NDLON,NFLEVG))
        ALLOCATE (ZPRSFO(NDLON,NFLEVG))
        ALLOCATE (ZPRSHO(NDLON,0:NFLEVG))
      ENDIF

      LLFIRST = .TRUE.

      VARIABLE_LOOP : DO JVAR=1,INVARS
        IFLDOFF = SUM(INLEVS(1:JVAR-1))

!     ------------------------------------------------------------------

!*    5.1   Identify field
!           --------------

        IF (IFIELDS(JVAR).EQ.NGRBU ) THEN
          IF (LLVORT) CYCLE VARIABLE_LOOP  ! take vorticity if available
          IOFF = NFCEBVO
        ELSEIF (IFIELDS(JVAR).EQ.NGRBVO) THEN
          IOFF = NFCEBVO
        ELSEIF (IFIELDS(JVAR).EQ.NGRB23) THEN
          IF (.NOT.LSTABAL) CYCLE VARIABLE_LOOP
          IOFF = NFCEBD
        ELSEIF (IFIELDS(JVAR).EQ.NGRBGH) THEN
          IF (LSTABAL) CYCLE VARIABLE_LOOP
          IOFF = NFCEBZ
        ELSEIF (IFIELDS(JVAR).EQ.NGRBQ) THEN
          IF (.NOT.LRDQERR) CYCLE VARIABLE_LOOP
          IOFF = NFCEBQ
        ELSEIF (IFIELDS(JVAR).EQ.NGRB21) THEN
          IF (.NOT.LSTABAL) CYCLE VARIABLE_LOOP
          IOFF = NFCEBTU
        ELSEIF (IFIELDS(JVAR).EQ.NGRBO3) THEN
          IF (.NOT.LSPO3) CYCLE VARIABLE_LOOP
          IOFF = NFCEBO3
        ELSEIF (IFIELDS(JVAR).EQ.NGRB22) THEN
          IF (.NOT.LSTABAL) CYCLE VARIABLE_LOOP
          IOFF = NFCEBSPU
        ELSE
          WRITE(NULOUT,
     &     '('' INVALID VARIABLE FOUND ON FORECAST ERROR FILE'',
     &     '' - SUBROUTINE *SUINFCE*  CODE '',I4)') IFIELDS(JVAR)
          CYCLE VARIABLE_LOOP
        ENDIF

        IF (LMESSP) THEN
          ALLOCATE (ZPRSFI(NPROMA,  INLEVS(JVAR)))
          ALLOCATE (ZVALH (NPROMA,0:INLEVS(JVAR)))

          IPCT=1
          MESSP_LOOP : DO JKGLO=1,NGPTOT,NPROMA
            ISTC=1
            IENDC=MIN(NPROMA,NGPTOT-JKGLO+1)
            IF(JVAR.NE.1) THEN
              CALL SC2RDG(NPROMA,IPCT,NOFCEF,NIOFCE,NDGSA,FCEBUF,
     &         NLENFCEB,NSTAFCEB(IPCT),JKGLO,LIOFCE,
     &         ISTC,IENDC,NPCKFFCE,NEXPBFCE,ZFCE)
            ELSE
              ZFCE(:,:) = 0.0
            ENDIF

!     5.2   Interpolate in the vertical  (Message Passing)

            IF (INLEVS(JVAR).NE.1) THEN

              IF (NLOSP.EQ.1) THEN
                DO JK=ISTC,IENDC
                  ZPRSHO(JK,NFLEVG)=     PFIELD(JKGLO-1+JK)
                ENDDO
              ELSE
                DO JK=ISTC,IENDC
                  ZPRSHO(JK,NFLEVG)= EXP(PFIELD(JKGLO-1+JK))
                ENDDO
              ENDIF

              CALL GPPRE(NPROMA,ISTC,IENDC,NFLEVG,VAH,VBH,ZPRSHO,ZPRSFO)

              DO JLEV=1,INLEVS(JVAR)
                DO JK=ISTC,IENDC
                  ZPRSFI(JK,JLEV) =  ZA(JLEV,JVAR)
     &                       + ZPRSHO(JK,NFLEVG)*ZB(JLEV,JVAR)
                  ZVALH (JK,JLEV) = ZIGRID(JKGLO-1+JK,JLEV+IFLDOFF)
                ENDDO
              ENDDO

              ZVALH(ISTC:IENDC,0) = ZVALH(ISTC:IENDC,1)

              IF (ISTC.NE.1) THEN
                WRITE (NULOUT,*) 'SUINFCE calls SUVIFCE with ISTC.ne.1'
                CALL ABOR1 ('SUINFCE calls SUVIFCE with ISTC.ne.1')
              ENDIF

              CALL SUVIFCE (ZVALH,ZPRSFI,NPROMA,IENDC-ISTC+1,
     &                      INLEVS(JVAR),ZVALM,ZPRSFO,NFLEVG)

              DO JLEV=1,NFLEVG
                DO JK=ISTC,IENDC
                  ZFCE(JK,IOFF+JLEV) = ZVALM(JK,JLEV)
                ENDDO
              ENDDO

!     5.3   Don't interpolate single level data

            ELSE
              DO JK=ISTC,IENDC
                ZFCE(JK,IOFF+1) = ZIGRID(JKGLO-1+JK,IFLDOFF+1)
              ENDDO
            ENDIF

!     IN THE CASE OF HEIGHT CONVERT FROM HEIGHT TO GEOPOTENTIAL

            IF (IOFF.EQ.NFCEBZ) THEN
              DO JLEV=1,NFLEVG
                DO JK=ISTC,IENDC
                  ZFCE(JK,IOFF+JLEV) = ZFCE(JK,IOFF+JLEV)*RG
                ENDDO
              ENDDO
            ENDIF

!     IN THE CASE OF WIND, CALCULATE APPROPRIATE VORTICITY ERRORS

            IF (IOFF.EQ.NFCEBVO .AND. .NOT.LLVORT) THEN
              DO JLEV=1,NFLEVG
                DO JK=ISTC,IENDC
                  ZFCE(JK,IOFF +JLEV) = ZFCE(JK,IOFF+JLEV)
     &                                 *FCEMN(JLEV,NFCEMVO)
     &                                 /FCEMN(JLEV,NFCEMU)
                ENDDO
              ENDDO
            ENDIF

!     CALCULATE APPROPRIATE DIVERGENCE ERRORS IF NOT AVAILABLE

            IF (LLFIRST .AND. .NOT.LLDIV .AND. LSTABAL) THEN
              DO JLEV=1,NFLEVG
                DO JK=ISTC,IENDC
                  ZFCE(JK,NFCEBD+JLEV) = FCEMN(JLEV,NFCEMD)
                ENDDO
              ENDDO
            ENDIF

!     CALCULATE UNBALANCED TEMPERATURE IF NOT AVAILABLE

            IF (LLFIRST .AND. .NOT.LLTU .AND. LSTABAL) THEN
              DO JLEV=1,NFLEVG
                DO JK=ISTC,IENDC
                  ZFCE(JK,NFCEBTU+JLEV) = FCEMN(JLEV,NFCEMTU)
                ENDDO
              ENDDO
            ENDIF

!     CALCULATE UNBALANCED OZONE IF NOT AVAILABLE

            IF (LLFIRST .AND. .NOT.LLO3 .AND. LSPO3) THEN
              DO JLEV=1,NFLEVG
                DO JK=ISTC,IENDC
                  ZFCE(JK,NFCEBO3+JLEV) = FCEMN(JLEV,NFCEMO3)
                ENDDO
              ENDDO
            ENDIF

!     CALCULATE UNBALANCED LNSP IF NOT AVAILABLE

            IF (LLFIRST .AND. .NOT.LLLNSPU .AND. LSTABAL) THEN
              DO JK=ISTC,IENDC
                ZFCE(JK,NFCEBSPU+1) = FCEMNPU
              ENDDO
            ENDIF
!     ------------------------------------------------------------------

!*    7.    SAVE THE INTERPOLATED VALUES IN FCEBUF  (Message Passing)
!           ---------------------------------------------------------

            CALL SC2WRG(NPROMA,IPCT,NOFCEF,NIOFCE,NDGSA,
     &           FCEBUF,NLENFCEB,NSTAFCEB(IPCT),JKGLO,LIOFCE,
     &           ISTC,IENDC,NPCKFFCE,NEXPBFCE,ZFCE)

          ENDDO MESSP_LOOP

        ELSE

!     ------------------------------------------------------------------

          ALLOCATE (ZVALH (NDLON,0:INLEVS(JVAR)))
          ALLOCATE (ZPRSFI(NDLON,  INLEVS(JVAR)))

          SHMEM_LOOP : DO JJPCT=NDGSA,NSLBR
            IF (NSLBCT(3,JJPCT) .EQ. 1 ) THEN
              ISTROW  = MAX(1,NSLBCT(1,JJPCT))
              IENDROW = MIN(NDGL,NSLBCT(2,JJPCT))
              IST    = NCIST(ISTROW)
              IEND   = NCIEND(IENDROW)
              IPCT   = JJPCT
              ISTC   = NCIST(ISTROW)
              IENDC  = NCIEND(IENDROW)
              IF(JVAR.NE.1) THEN
                CALL SC2RDG(NPROMA,IPCT,NOFCEF,NIOFCE,NDGSA,FCEBUF,
     &           NLENFCEB,NSTAFCEB(IPCT),1,LIOFCE,
     &           ISTC,IENDC,NPCKFFCE,NEXPBFCE,ZFCE)
              ELSE
                ZFCE(:,:) = 0.0
              ENDIF

              DO JLAT=ISTROW,IENDROW
                ILON = NLOEN(JLAT)
                ISTAB = NSTABUF(JLAT)

!     5.2    Interpolate in the vertical  (Shared Memory)

                IF (INLEVS(JVAR).NE.1) THEN

                  IF (NLOSP.EQ.1) THEN
                    DO JLON=1,ILON
                      ZPRSHO(JLON,NFLEVG)=    PFIELD(JLON+NSTAGP(JLAT))
                    ENDDO
                  ELSE
                    DO JLON=1,ILON
                      ZPRSHO(JLON,NFLEVG)=EXP(PFIELD(JLON+NSTAGP(JLAT)))
                    ENDDO
                  ENDIF

                  CALL GPPRE(NDLON,1,ILON,NFLEVG,VAH,VBH,ZPRSHO,ZPRSFO)

                  ILATOFF = SUM(NLOEN(1:JLAT-1))
                  DO JLEV=1,INLEVS(JVAR)
                    DO JLON=1,ILON
                      ZPRSFI(JLON,JLEV) = ZA(JLEV,JVAR)
     &                           + ZPRSHO(JLON,NFLEVG)*ZB(JLEV,JVAR)
                      ZVALH(JLON,JLEV) =
     &                             ZIGRID(JLON+ILATOFF,JLEV+IFLDOFF)
                    ENDDO
                  ENDDO

                  ZVALH(:,0) = ZVALH(:,1)

                  CALL SUVIFCE (ZVALH,ZPRSFI,NDLON,ILON,INLEVS(JVAR),
     &                          ZVALM,ZPRSFO,NFLEVG)

                  DO JLEV=1,NFLEVG
                    DO JLON=1,ILON
                      ZFCE(ISTAB+JLON,IOFF+JLEV) = ZVALM(JLON,JLEV)
                    ENDDO
                  ENDDO

!     5.3   Don't interpolate single level data

                ELSE
                  DO JLON=1,ILON
                    ZFCE(ISTAB+JLON,IOFF+1) =
     &                            ZIGRID(JLON+ILATOFF,IFLDOFF+1)
                  ENDDO
                ENDIF

!     IN THE CASE OF HEIGHT CONVERT FROM HEIGHT TO GEOPOTENTIAL

                IF (IOFF.EQ.NFCEBZ) THEN
                  DO JLEV=1,NFLEVG
                    DO JLON=1,ILON
                      ZFCE(ISTAB+JLON,IOFF+JLEV) = 
     &                     ZFCE(ISTAB+JLON,IOFF+JLEV)*RG
                    ENDDO
                  ENDDO
                ENDIF

!     IN THE CASE OF WIND, CALCULATE APPROPRIATE VORTICITY ERRORS

                IF (IOFF.EQ.NFCEBVO .AND. .NOT.LLVORT) THEN
                  DO JLEV=1,NFLEVG
                    DO JLON=1,ILON
                      ZFCE(ISTAB+JLON,IOFF+JLEV) =
     &                  ZFCE(ISTAB+JLON,IOFF+JLEV)*FCEMN(JLEV,NFCEMVO)
     &                                            /FCEMN(JLEV,NFCEMU)
                    ENDDO
                  ENDDO
                ENDIF

!     CALCULATE APPROPRIATE DIVERGENCE ERRORS IF NOT AVAILABLE

                IF (LLFIRST .AND. .NOT.LLDIV .AND. LSTABAL) THEN
                  DO JLEV=1,NFLEVG
                    DO JLON=1,ILON
                      ZFCE(ISTAB+JLON,NFCEBD+JLEV) = FCEMN(JLEV,NFCEMD)
                    ENDDO
                  ENDDO
                ENDIF

!     CALCULATE UNBALANCED TEMPERATURE IF NOT AVAILABLE

                IF (LLFIRST .AND. .NOT.LLTU .AND. LSTABAL) THEN
                  DO JLEV=1,NFLEVG
                    DO JLON=1,ILON
                      ZFCE(ISTAB+JLON,NFCEBTU+JLEV)= FCEMN(JLEV,NFCEMTU)
                    ENDDO
                  ENDDO
                ENDIF

!     CALCULATE UNBALANCED OZONE IF NOT AVAILABLE

                IF (LLFIRST .AND. .NOT.LLO3 .AND. LSPO3) THEN
                  DO JLEV=1,NFLEVG
                    DO JLON=1,ILON
                      ZFCE(ISTAB+JLON,NFCEBO3+JLEV)= FCEMN(JLEV,NFCEMO3)
                    ENDDO
                  ENDDO
                ENDIF

!     CALCULATE UNBALANCED LNSP IF NOT AVAILABLE

                IF (LLFIRST .AND. .NOT.LLLNSPU .AND. LSTABAL) THEN
                  DO JLON=1,ILON
                    ZFCE(ISTAB+JLON,NFCEBSPU+1) = FCEMNPU
                  ENDDO
                ENDIF

!     ------------------------------------------------------------------

!*    7.    SAVE THE INTERPOLATED VALUES IN FCEBUF (SHARED MEMORY)
!           ------------------------------------------------------

                ZFCE(ISTAB,:)        = ZFCE(ISTAB+ILON,:)
                ZFCE(ISTAB+ILON+1,:) = ZFCE(ISTAB+1,:)
                ZFCE(ISTAB+ILON+2,:) = ZFCE(ISTAB+2,:)
              ENDDO
              CALL SC2WRG(NPROMA,IPCT,NOFCEF,NIOFCE,NDGSA,
     &             FCEBUF,NLENFCEB,NSTAFCEB(IPCT),1,LIOFCE,
     &             ISTC,IENDC,NPCKFFCE,NEXPBFCE,ZFCE)
            ENDIF

          ENDDO SHMEM_LOOP

        ENDIF

        DEALLOCATE (ZVALH)
        DEALLOCATE (ZPRSFI)

        LLFIRST = .FALSE.
      ENDDO VARIABLE_LOOP

!     ------------------------------------------------------------------

      DEALLOCATE (ZIGRID)
      DEALLOCATE (ZVALM)
      DEALLOCATE (ZPRSFO)
      DEALLOCATE (ZPRSHO)

!*    7.     Generate Q forecast errors

      IF (.NOT.(LLQ.AND.LRDQERR)) THEN
        IF (LRDQERR) THEN
          WRITE(NULOUT,
     &     '(/'' WARNING: LRDQERR=.TRUE. BUT FC ERROR FILE DOES NOT '//
     &     'CONTAIN Q ERRORS''/'//
     &       '''          BACKGROUND ERRORS FOR Q WILL BE '//
     &     'CALCULATED FROM Q FIELD''/)')
          LRDQERR = .FALSE.
        ENDIF
        NSTEP=-999
        NSPLI=-999
        CALL STEPO('0IB00Z000')
      ENDIF

!*    8.  Calculate Horizontal Pattern or Vertical Profile of bg error

      IF (LCFCE .OR. .NOT.L3DBGERR) THEN
        CALL SUMDFCE
      ELSE
        CALL SUPRFFCE
      ENDIF

!*    9.  Apply map factor to U and V and do separation

      CALL STEPO('00000Y000')

!     ------------------------------------------------------------------
 9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)     

      RETURN
      END SUBROUTINE SUINFCE
