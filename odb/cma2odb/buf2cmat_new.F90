SUBROUTINE BUF2CMAT_NEW(KOUT, KBTYP,KBSUBT,KOBTYP,KCDTYP)

!**** SUBROUTINE BUF2CMAT_NEW - CONVERT BUFR TYPE AND SUBTYPE TO CMA
!                           OBS. AND CODE TYPE

!        D. VASILJEVIC   ECMWF     21/9/94

!     PURPOSE
!     -------

!        CONVERT BUFR TYPE AND SUBTYPE TO CMA OBS. AND CODE TYPE

!**   INTERFACE
!     ---------

!        CALL BUF2CMAT_NEW(KOUT, KBTYP,KBSUBT,KOBTYP,KCDTYP)

!     WHERE:
!           KOUT   = STDERR OUTPUT UNIT
!           KBTYP  = INPUT BUFR TYPE
!           KBSUBT = INPUT BUFR SUBTYPE
!           KOBTYP = CMA OBS. TYPE
!           KCDTYP = CMA CODE TYPE

!        BUF2CMAT_NEW IS CALLED BY SUBROUTINES:

!     METHOD
!     ------

!        KBTYP AND KBSUBT ARE TAKEN FROM NSEC1(6) AND NSEC1(7) (NOT
!     NKEY). ALL KNOWN COMBINATIONS ARE MAPPED ONTO THE CORRESPONDING
!     VALUES OF CMA.
!        IF THE INPUT BUFR TYPE AND SUBTYPE ARE NOT KNOWN, THE PROGRAM
!     TERMINATES WITH AN ERROR MESSAGE.

!     EXTERNALS
!     ---------

!        ENDRUN - ERROR EXIT ROUTINE

!-----------------------------------------------------------------------


USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE YOMCOCTP , ONLY : NSYNOP   ,NSRSCD   ,NATSCD   ,NSHSCD   ,&
            &NSHRED   ,NATSHS   ,NAIREP   ,NAIRCD   ,NCOLBA   ,&
            &NAMDAR   ,NACARS   ,NSATOB   ,NSTBCD   ,NSTB86   ,&
            &NSTB87   ,NROCOB   ,NROCSH   ,NDRIBU   ,NDRBCD   ,&
            &NBATHY   ,NTESAC   ,NTEMP    ,NLDTCD   ,NSHTCD   ,&
            &NTDROP   ,NMBTMP   ,NPILOT   ,NLDPCD   ,NSHPCD   ,&
            &NWPPCD   ,NSATEM   ,NSTMCD   ,NSTOVS   ,NSTRESAT   ,&
            &NGTHRB   ,NGTHR1   ,NGTHR2   ,NSSMI    ,NPAOB    ,&
            &NPABCD   ,NSCATT   ,NSCAT1   ,NSCAT2   ,NSCAT3   ,&
            &NSCAT4   ,NSCAT5   ,NSCAT6   ,NEWPPCD  ,NMETAR   ,&
            &NPGPS    ,NLIMB    ,NGPSRO   ,NDWLPCD  ,NSMOS    ,&
            &NTCWC    ,NGBRAD   ,NRADRR   ,NADSCD   ,NLIDAR   ,&
            &NALLSKY  ,NHRLTE   ,NHRSTE
USE YOMBOCTP , ONLY : NBOTLSUR ,NBLSSTSY ,NBLSSTH1 ,NBLSSTSA ,&
            &NBLSSTH2 ,NBLSSTAS ,NBLSSTH3 ,NBOTSSUR ,NBSSSTD1 ,&
            &NBSSSTAS ,NBSSSTRS ,NBSSSTS1 ,NBSSSTS2 ,NBSSSTD2 ,&
            &NBSSSTD3 ,NBOTUPAS ,NBUSSTPI ,NBUSSTPS ,NBUSSTWP ,&
            &NBUSSTTS ,NBUSSTTD ,NBUSSTTM ,NBUSSTTE ,NBOTSATS ,&
            &NBSSTHT1 ,NBSSTHT2 ,NBSSTHT3 ,NBSSTHT4 ,NBSSTPAO ,&
            &NBSSTSLT ,NBSSTSPW ,NBSSTSHT ,NBSSTSME ,NBSSTTLT ,&
            &NBSSTTPW ,NBSSTTHT ,NBSSTTME ,NBSSTRO3 ,NBOTAIRE ,&
            &NBAISTAI ,NBAISTCO ,NBAISTAM ,NBAISTAC ,NBOTSATO ,&
            &NBSOSTTW ,NBSOSTWO ,NBSOSTT1 ,NBSOSTT2 ,NBSOST86 ,&
            &NBSOST87 ,NBOTERS1 ,NBSSTHT5 ,NBUSSTTR ,NBUSSTRS ,&
            &NBSOST89 ,NBERST01 ,NBERST02 ,NBERST03 ,NBERST04 ,&
            &NBERST05 ,NBERST06 ,NBERST07 ,NBOTPAOB ,NBPAST01 ,&
            &NBSSSTTR ,NBSSSTTI ,NBADLS   ,NBUSSHLT ,NBUSSHST ,&
            &NBSSSTD1I,NBSSSTASI,NBSSSTRSI,NBSSSTS1I,NBSSSTS2I,&
            &NBSSSTD2I,NBSSSTD3I,NBUSSTWPE,NBSSTHT6 ,NBSOST189,NBSOST212,&
            &NBMETAR  ,NBPGPS   ,NBGPSRO  ,NBSSST_SSMIS,NBSSST_AMSRE,&
            &NBSSST_AMSR2,&
            &NBSSST_IRAS,NBSSST_MWTS,NBSSST_MWHS,NBSSST_MWRI, &
            &NBGRG,NBGRGAK,NBGRGAKAP,NBGO3,NBSSST_WINDSAT, &
            &NBSSST_ATMS,NBSOST190,&
            &NBSSTDWL ,NBSSIASI,NBSSCRIS,NBMODIS,NBGHG, NBGHGAK,&
            &NBOTSMOS ,NBSMOS01, NBRADRR,NBOTRADA,NBOTRADIANCE

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER(KIND=JPIM) :: KOUT
INTEGER(KIND=JPIM) :: KBSUBT
INTEGER(KIND=JPIM) :: KBTYP
INTEGER(KIND=JPIM) :: KCDTYP
INTEGER(KIND=JPIM) :: KOBTYP


!*       0.             LAND SURFACE DATA
!                       -----------------

IF(KBTYP == NBOTLSUR)               THEN
  KOBTYP = NSYNOP

!*          0.1         (0,3)    - AUTOMATIC LAND SYNOP

  IF(KBSUBT == NBLSSTAS)              THEN
    KCDTYP = NATSCD

!*          0.2         (0,4)    - AUTOMATIC LAND SYNOP (HIGH)

  ELSEIF(KBSUBT == NBLSSTH3)         THEN
    KCDTYP = NATSCD

!*          0.3         (0,1)    - SYNOP

  ELSEIF(KBSUBT == NBLSSTSY)         THEN
    KCDTYP = NSRSCD

!*          0.4         (0,2)    - SYNOP

  ELSEIF(KBSUBT == NBLSSTH1)         THEN
    KCDTYP = NSRSCD

!*          0.5         (0,9)    - ABBREVIATED SYNOP

  ELSEIF(KBSUBT == NBLSSTSA)         THEN
    KCDTYP = NSRSCD

!*          0.6         (0,10)   - ABBREVIATED SYNOP

  ELSEIF(KBSUBT == NBLSSTH2)         THEN
    KCDTYP = NSRSCD

!*          0.7         (0,140)  - METAR

  ELSEIF(KBSUBT == NBMETAR)         THEN
    KCDTYP = NMETAR

!*          0.7         (0,147)  - AUTO METAR

  ELSEIF(KBSUBT == 147    )         THEN
    KCDTYP = NMETAR

!*          0.9         (0,28)   - ADDITIONAL LAND DATA

  ELSEIF(KBSUBT == NBADLS)         THEN
    KCDTYP = NADSCD


!*          0.10                 - NOT KNOWN BUFR SUBTYPE

  ELSE
    WRITE(KOUT,'(''0ERROR IN SUBROUTINE BUF2CMAT_NEW'')')
    WRITE(KOUT,'('' UNKNOWN BUFR SUBTYPE'')')
    WRITE(KOUT,'('' BUFR TYPE    = '',I10)') KBTYP
    WRITE(KOUT,'('' BUFR SUBTYPE = '',I10)') KBSUBT
    CALL ABOR1('SUBROUTINE BUF2CMAT_NEW')
  ENDIF
!*
!-----------------------------------------------------------------------

!*       1.             SEA SURFACE DATA
!                       ----------------

ELSEIF(KBTYP == NBOTSSUR)            THEN

!*          1.1         (1,21)   - DRIBU 1

  IF(KBSUBT == NBSSSTD1)             THEN
    KOBTYP = NDRIBU
    KCDTYP = NDRBCD

!*          1.2         (1,13)   - AUTOMATIC SHIP

  ELSEIF(KBSUBT == NBSSSTAS)        THEN
    KOBTYP = NSYNOP
    KCDTYP = NATSHS

!*          1.3         (1,19)   - REDUCED SHIP

  ELSEIF(KBSUBT == NBSSSTRS)        THEN
    KOBTYP = NSYNOP
    KCDTYP = NSHRED

!*          1.4         (1,11)   - SHIP 1

  ELSEIF(KBSUBT == NBSSSTS1)        THEN
    KOBTYP = NSYNOP
    KCDTYP = NSHSCD

!*          1.5         (1, 9)   - SHIP 2

  ELSEIF(KBSUBT == NBSSSTS2)        THEN
    KOBTYP = NSYNOP
    KCDTYP = NSHSCD

!*          1.6         (1,22)   - SHIP 3 (BATHY)

  ELSEIF(KBSUBT == NBSSSTD2)        THEN
    KOBTYP = NDRIBU
    KCDTYP = NBATHY

!*          1.7         (1,23)   - SHIP 4 (TESAC)

  ELSEIF(KBSUBT == NBSSSTD3)        THEN
    KOBTYP = NDRIBU
    KCDTYP = NTESAC

!*          1.8         (1,21)   - DRIBU 1 - INVENTED

  ELSEIF(KBSUBT == NBSSSTD1I)       THEN
    KOBTYP = NDRIBU
    KCDTYP = NDRBCD

!*          1.9         (1,13)   - AUTOMATIC SHIP - INVENTED

  ELSEIF(KBSUBT == NBSSSTASI)       THEN
    KOBTYP = NSYNOP
    KCDTYP = NATSHS

!*          1.10        (1,19)   - REDUCED SHIP - INVENTED

  ELSEIF(KBSUBT == NBSSSTRSI)       THEN
    KOBTYP = NSYNOP
    KCDTYP = NSHRED

!*          1.11        (1,11)   - SHIP 1 - INVENTED

  ELSEIF(KBSUBT == NBSSSTS1I)       THEN
    KOBTYP = NSYNOP
    KCDTYP = NSHSCD

!*          1.12        (1, 9)   - SHIP 2 - INVENTED

  ELSEIF(KBSUBT == NBSSSTS2I)       THEN
    KOBTYP = NSYNOP
    KCDTYP = NSHSCD

!*          1.13        (1,22)   - SHIP 3 (BATHY) - INVENTED

  ELSEIF(KBSUBT == NBSSSTD2I)       THEN
    KOBTYP = NDRIBU
    KCDTYP = NBATHY

!*          1.14        (1,23)   - SHIP 4 (TESAC) - INVENTED

  ELSEIF(KBSUBT == NBSSSTD3I)       THEN
    KOBTYP = NDRIBU
    KCDTYP = NTESAC

!*          1.15        (1,110)  - Ground-based GPS

  ELSEIF(KBSUBT == NBPGPS)         THEN
    KOBTYP = NSYNOP
    KCDTYP = NPGPS

!*          1.16                 - NOT KNOWN BUFR SUBTYPE

  ELSE
    WRITE(KOUT,'(''0ERROR IN SUBROUTINE BUF2CMAT_NEW'')')
    WRITE(KOUT,'('' UNKNOWN BUFR SUBTYPE'')')
    WRITE(KOUT,'('' BUFR TYPE    = '',I10)') KBTYP
    WRITE(KOUT,'('' BUFR SUBTYPE = '',I10)') KBSUBT
    CALL ABOR1('SUBROUTINE BUF2CMAT_NEW')
  ENDIF
!*
!-----------------------------------------------------------------------

!*       2.             UPPER AIR SOUNDINGS
!                       -------------------

ELSEIF(KBTYP == NBOTUPAS)            THEN

!*          2.1         (2,91)   - PILOT

  IF(KBSUBT == NBUSSTPI)             THEN
    KOBTYP = NPILOT
    KCDTYP = NLDPCD

!*          2.2         (2,92)   - SHIP PILOT

  ELSEIF(KBSUBT == NBUSSTPS)        THEN
    KOBTYP = NPILOT
    KCDTYP = NSHPCD

!*          2.3         (2, 95)   - WIND PROFILERS (AMERICAN)

  ELSEIF(KBSUBT == NBUSSTWP)        THEN
    KOBTYP = NPILOT
    KCDTYP = NWPPCD

!*          2.4         (2,102)   - SHIP TEMP

  ELSEIF(KBSUBT == NBUSSTTS)        THEN
    KOBTYP = NTEMP
    KCDTYP = NSHTCD

!*          2.5         (2,103)   - TEMP DROP SONDE

  ELSEIF(KBSUBT == NBUSSTTD)        THEN
    KOBTYP = NTEMP
    KCDTYP = NTDROP

!*          2.6         (2,106)   - MOBILE TEMP

  ELSEIF(KBSUBT == NBUSSTTM)        THEN
    KOBTYP = NTEMP
    KCDTYP = NMBTMP

!*          2.7         (2,101)   - TEMP

  ELSEIF(KBSUBT == NBUSSTTE)        THEN
    KOBTYP = NTEMP
    KCDTYP = NLDTCD

!*          2.8         (2,104)   - ROCOB TEMP

  ELSEIF(KBSUBT == NBUSSTTR)        THEN
    KOBTYP = NTEMP
    KCDTYP = NROCOB

!*          2.9         (2,105)   - SHIP ROCOB TEMP

  ELSEIF(KBSUBT == NBUSSTRS)        THEN
    KOBTYP = NTEMP
    KCDTYP = NROCSH

!*          2.10        (2, 96)   - WIND PROFILERS (EUROPEAN; HEIGHT)

  ELSEIF(KBSUBT == NBUSSTWPE)       THEN
    KOBTYP = NPILOT
    KCDTYP = NEWPPCD

!*          2.11        (2,109)   - High Res Land TEMP

  ELSEIF(KBSUBT == NBUSSHLT )       THEN
    KOBTYP = NTEMP
    KCDTYP = NHRLTE

!*          2.12        (2,111)   - High Res Ship TEMP

  ELSEIF(KBSUBT == NBUSSHST )       THEN
    KOBTYP = NTEMP
    KCDTYP = NHRSTE

!*          2.13                  - NOT KNOWN BUFR SUBTYPE

  ELSE
    WRITE(KOUT,'(''0ERROR IN SUBROUTINE BUF2CMAT_NEW'')')
    WRITE(KOUT,'('' UNKNOWN BUFR SUBTYPE'')')
    WRITE(KOUT,'('' BUFR TYPE    = '',I10)') KBTYP
    WRITE(KOUT,'('' BUFR SUBTYPE = '',I10)') KBSUBT
    CALL ABOR1('SUBROUTINE BUF2CMAT_NEW')
  ENDIF
!*
!-----------------------------------------------------------------------

!        3.             SATELLITE SOUNDINGS
!                       -------------------

ELSEIF (KBTYP == NBOTSATS .OR. KBTYP == NBOTRADIANCE)  THEN

!*          3.1         (3,0)    - HIGH RESOLUTION TOVS

  IF(KBSUBT == NBSSTHT1)             THEN
    KOBTYP = NSATEM
    KCDTYP = NGTHR2

!*          3.2         (3,51)   - HIGH RESOLUTION TOVS

  ELSEIF(KBSUBT == NBSSTHT2)        THEN
    KOBTYP = NSATEM
    KCDTYP = NGTHR2

!*          3.2.1       (3,53)   - HIGH RESOLUTION TOVS (RTOVS)

  ELSEIF(KBSUBT == NBSSTHT3)        THEN
    KOBTYP = NSATEM
    KCDTYP = NGTHR1

!*          3.2.2       (3,54)   - LEVEL-1C RADIANCE DATA:
!                                  TOVB:
!                                  1. HIRS,MSU,SSU (NOAA14)
!                                  2. HIRS,MSU     (NOAA11)

  ELSEIF(KBSUBT == NBSSTHT4)        THEN
    KOBTYP = NSATEM
    KCDTYP = NGTHRB

!*          3.2.3       (3,55)   - LEVEL-1C RADIANCE DATA:
!                                  ATOV:
!                                  1. HIRS,AMSU-A,AMSU-B (NOAA15)

#ifdef BOM 
! ukmo atovs
  ELSEIF(KBSUBT == NBSSTHT5 .OR. KBSUBT == 60)        THEN
#else
  ELSEIF(KBSUBT == NBSSTHT5)        THEN
#endif
    KOBTYP = NSATEM
    KCDTYP = NGTHRB

!*          3.2.3a1      (3,154)   - LEVEL-1C RADIANCE DATA FY3A:
  ELSEIF(KBSUBT == NBSSST_IRAS .OR. KBSUBT == NBSSST_MWTS &
         .OR. KBSUBT == NBSSST_MWHS ) THEN
    KOBTYP = NSATEM
    KCDTYP = NGTHRB


!*          3.2.3a      (3,57)   - LEVEL-1C RADIANCE DATA:
!                                  IASI:

  ELSEIF(KBSUBT == NBSSIASI)        THEN
    KOBTYP = NSATEM
    KCDTYP = NGTHRB

!*          3.2.3a1      (3,57)   - CRIS L-1C RADIANCE DATA:
!                                  CRIS: (subtype 202,type 21) 

  ELSEIF(KBSUBT == NBSSCRIS)        THEN
    KOBTYP = NSATEM
    KCDTYP = NGTHRB



!*          3.2.3b      (3,57)   - LEVEL-1C RADIANCE DATA:
!                                  AIRS:

#ifdef BOM
! iasi = 240
  ELSEIF(KBSUBT == NBSSTHT6 .OR. KBSUBT == 240)        THEN
#else
  ELSEIF(KBSUBT == NBSSTHT6)        THEN
#endif
    KOBTYP = NSATEM
    KCDTYP = NGTHRB

!*          3.2.3c      (3,201)   - LEVEL-1C RADIANCE DATA:
!                                  ATMS:

  ELSEIF(KBSUBT == NBSSST_ATMS )        THEN
    KOBTYP = NSATEM
    KCDTYP = NGTHRB

!*          3.2.4    (3,129),(3,59),(3,49),(3,156)            
!*                   SSMIS,  TRMM,  AMSRE, WINDSAT
!*                   NB SSM/I is (12,127) - see later

  ELSEIF(     KBSUBT == NBSSSTTR .OR. KBSUBT == NBSSST_SSMIS &
   &     .OR. KBSUBT == NBSSST_MWRI &
   &     .OR. KBSUBT == NBSSST_AMSRE .OR. KBSUBT == NBSSST_AMSR2 .OR. KBSUBT == NBSSST_WINDSAT ) THEN
    KCDTYP = NSSMI
    KOBTYP = NALLSKY

!*          3.2.5       (3,130)  - TMI

  ELSEIF(KBSUBT == NBSSSTTI)        THEN
    KOBTYP = NSATEM
    WRITE(KOUT,'(''0ERROR IN SUBROUTINE BUF2CMAT_NEW'')')
    WRITE(KOUT,'('' UNKNOWN CMA CODE TYPE'')')
    WRITE(KOUT,'('' BUFR TYPE    = '',I10)') KBTYP
    WRITE(KOUT,'('' BUFR SUBTYPE = '',I10)') KBSUBT
    CALL ABOR1('SUBROUTINE BUF2CMAT_NEW')


!*          3.3         (3,161)  - PAOB

  ELSEIF(KBSUBT == NBSSTPAO)        THEN
    KOBTYP = NPAOB
    KCDTYP = NPABCD

!*          3.4         (3,61)   - SATEM, LOW LEVEL TEMPERATURES

  ELSEIF(KBSUBT == NBSSTSLT)        THEN
    KOBTYP = NSATEM
    KCDTYP = NSTMCD

!*          3.5         (3,62)   - SATEM, PWC

  ELSEIF(KBSUBT == NBSSTSPW)        THEN
    KOBTYP = NSATEM
    KCDTYP = NSTMCD

!*          3.6         (3,63)   - SATEM, HIGH LEVEL TEMPERATURES

  ELSEIF(KBSUBT == NBSSTSHT)       THEN
    KOBTYP = NSATEM
    KCDTYP = NSTMCD

!*          3.7         (3,65)   - MERGED SATEM

  ELSEIF(KBSUBT == NBSSTSME)       THEN
    KOBTYP = NSATEM
    KCDTYP = NSTMCD

!*          3.8         (3,71)   - 250KM TOVS, LOW LEVEL TEMPERATURES

  ELSEIF(KBSUBT == NBSSTTLT)       THEN
    KOBTYP = NSATEM
    KCDTYP = NSTOVS

!*          3.9         (3,72)   - 250KM TOVS, PWC

  ELSEIF(KBSUBT == NBSSTTPW)       THEN
    KOBTYP = NSATEM
    KCDTYP = NSTOVS

!*          3.10        (3,73)   - 250KM TOVS, HIGH LEVEL TEMPERATURES

  ELSEIF(KBSUBT == NBSSTTHT)       THEN
    KOBTYP = NSATEM
    KCDTYP = NSTOVS

!*          3.11        (3,75)   - MERGED 250KM TOVS

  ELSEIF(KBSUBT == NBSSTTME)       THEN
    KOBTYP = NSATEM
    KCDTYP = NSTOVS

!*          3.12        (3,205)  - RETRIEVED GEMS OZONE LAYERS
!                                  go through as ozone layers

  ELSEIF(KBSUBT == NBGO3)       THEN
    KOBTYP = NSATEM
    KCDTYP = NSTRESAT

!*          3.13        (3,206)  - RETRIEVED OZONE LAYERS

  ELSEIF(KBSUBT == NBSSTRO3)       THEN
    KOBTYP = NSATEM
    KCDTYP = NSTRESAT

!*          3.14        (3,207)  - MODIS AEROSOLS
  ELSEIF(KBSUBT == NBMODIS)       THEN
    KOBTYP = NSATEM
    KCDTYP = NSTRESAT

!*          3.15        (3,208)  - RETRIEVED GRG LAYERS
!                                  go through as ozone layers
  ELSEIF(KBSUBT == NBGRG)       THEN
    KOBTYP = NSATEM
    KCDTYP = NSTRESAT

!*          3.16a        (3,209)  - RETRIEVED GRG LAYERS with averaging kernels
!                                  go through as ozone layers
  ELSEIF(KBSUBT == NBGRGAK)       THEN
    KOBTYP = NSATEM
    KCDTYP = NSTRESAT

!*          3.16b        (3,217)  - RETRIEVED GRG LAYERS with averaging kernels
!                                  with apriori go through as ozone layers
  ELSEIF(KBSUBT == NBGRGAKAP)       THEN
    KOBTYP = NSATEM
    KCDTYP = NSTRESAT

!*          3.17        (3,215)  - SCIAMACHY COLUMN AVERAGE MIXING RATIO
  ELSEIF(KBSUBT == NBGHG)       THEN
    KOBTYP = NSATEM
    KCDTYP = NSTRESAT

!*          3.17b        (3,216)  - SCIAMACHY COLUMN AVERAGE MIXING RATIO with
!                                   averaging kernels
  ELSEIF(KBSUBT == NBGHGAK)       THEN
    KOBTYP = NSATEM
    KCDTYP = NSTRESAT

!*          3.18       (3,250)  - GPSRO

  ELSEIF(KBSUBT == NBGPSRO)        THEN
    KOBTYP = NLIMB
    KCDTYP = NGPSRO


!*          3.19        (3,251)  - WIND PROFILERS (AEOLUS; HEIGHT)

  ELSEIF(KBSUBT == NBSSTDWL)      THEN
    KOBTYP = NLIDAR
    KCDTYP = NDWLPCD

!*          3.20        (3,212) - MERIS

  ELSEIF(KBSUBT == NBSOST212)      THEN
    KOBTYP = NSATEM
!*AF 31032010    KCDTYP = NSSMI don't want to see MERIS as SSMI RAIN data
    KCDTYP = NTCWC
    
!*          3.21                 - NOT KNOWN BUFR SUBTYPE

  ELSE
    WRITE(KOUT,'(''0ERROR IN SUBROUTINE BUF2CMAT_NEW'')')
    WRITE(KOUT,'('' UNKNOWN BUFR SUBTYPE'')')
    WRITE(KOUT,'('' BUFR TYPE    = '',I10)') KBTYP
    WRITE(KOUT,'('' BUFR SUBTYPE = '',I10)') KBSUBT
    CALL ABOR1('SUBROUTINE BUF2CMAT_NEW')
  ENDIF
!*
!-----------------------------------------------------------------------

!        4.             AIREPS
!                       ------

ELSEIF(KBTYP == NBOTAIRE)            THEN
  KOBTYP = NAIREP

!*          4.1         (4,142)  - AIREP

  IF(KBSUBT == NBAISTAI)             THEN
    KCDTYP = NAIRCD

!*          4.2         (4,143)  - COLBA

  ELSEIF(KBSUBT == NBAISTCO)        THEN
    KCDTYP = NCOLBA


!*          4.3         (4,144)  - AMDAR
  ELSEIF(KBSUBT == NBAISTAM)        THEN
    KCDTYP = NAMDAR

!*          4.4         (4,145)  - ACAR

  ELSEIF(KBSUBT == NBAISTAC)        THEN
    KCDTYP = NACARS

!*          4.5                  - NOT KNOWN BUFR SUBTYPE

  ELSE
    WRITE(KOUT,'(''0ERROR IN SUBROUTINE BUF2CMAT_NEW'')')
    WRITE(KOUT,'('' UNKNOWN BUFR SUBTYPE'')')
    WRITE(KOUT,'('' BUFR TYPE    = '',I10)') KBTYP
    WRITE(KOUT,'('' BUFR SUBTYPE = '',I10)') KBSUBT
    CALL ABOR1('SUBROUTINE BUF2CMAT_NEW')
  ENDIF
!*
!-----------------------------------------------------------------------

!        5.             SATOBS
!                       ------

ELSEIF(KBTYP == NBOTSATO)            THEN
  KOBTYP = NSATOB

!*          5.1         (5,82)   - TEMPERATURE+WIND SATOBS

  IF(KBSUBT == NBSOSTTW)             THEN
    KCDTYP = NSTBCD

!*          5.2         (5,83)   - WIND ONLY SATOBS

  ELSEIF(KBSUBT == NBSOSTWO)        THEN
    KCDTYP = NSTBCD

!*          5.3         (5,84)   - TEMPERATURE ONLY SATOB 1

  ELSEIF(KBSUBT == NBSOSTT1)        THEN
    KCDTYP = NSTBCD

!*          5.4         (5,85)   - TEMPERATURE ONLY SATOB 2

  ELSEIF(KBSUBT == NBSOSTT2)        THEN
    KCDTYP = NSTBCD

!*          5.5         (5,86)   - HIGH RESOLUTION VIS WIND SATOB

  ELSEIF(KBSUBT == NBSOST86)        THEN
    KCDTYP = NSTB86

!*          5.6         (5,87)   - AMV SATOB

  ELSEIF(KBSUBT == NBSOST87)       THEN
    KCDTYP = NSTB87

!*          5.7         (5,89)   - GEOS RADIANCES

  ELSEIF(KBSUBT == NBSOST89)       THEN
    KOBTYP = NSATEM
    KCDTYP = NGTHRB

!*          5.8         (5,189)   - GEOS RADIANCES (12 chan. template, e.g. MSG)

  ELSEIF(KBSUBT == NBSOST189)      THEN
    KOBTYP = NSATEM
    KCDTYP = NGTHRB
    
!*          5.9         (5,190)   - GEOS ASR RADIANCES (12 chan. template, e.g. MSG)

  ELSEIF(KBSUBT == NBSOST190)      THEN
    KOBTYP = NSATEM
    KCDTYP = NGTHRB
    
!*          5.10                 - NOT KNOWN BUFR SUBTYPE

  ELSE
    WRITE(KOUT,'(''0ERROR IN SUBROUTINE BUF2CMAT_NEW'')')
    WRITE(KOUT,'('' UNKNOWN BUFR SUBTYPE'')')
    WRITE(KOUT,'('' BUFR TYPE    = '',I10)') KBTYP
    WRITE(KOUT,'('' BUFR SUBTYPE = '',I10)') KBSUBT
    CALL ABOR1('SUBROUTINE BUF2CMAT_NEW')
  ENDIF
!*
!-----------------------------------------------------------------------

ELSEIF(KBTYP == NBOTERS1)            THEN
  KOBTYP = NSCATT

!*          6.1         (12,8)   - ERS-1
!                       (12,122)
  IF(KBSUBT == NBERST01)             THEN
    KCDTYP = NSCAT1

!*          6.2         (12,122) - ERS-1/2

  ELSEIF(KBSUBT == NBERST02)        THEN
    KCDTYP = NSCAT2

!*          6.3         (12,127) - SSMI

  ELSEIF(KBSUBT == NBERST03)        THEN
    KCDTYP = NSSMI
    KOBTYP = NALLSKY

!*          6.4         (12,136) - NSCAT

  ELSEIF(KBSUBT == NBERST04)        THEN
    KCDTYP = NSCAT4

!*          6.5         (12,137) - QSCAT

  ELSEIF(KBSUBT == NBERST05)        THEN
    KCDTYP = NSCAT5

!*          6.6         (12,139) - ASCAT

  ELSEIF(KBSUBT == NBERST06)        THEN
    KCDTYP = NSCAT3

!*          6.7         (12,135) - OCEANSAT-2

  ELSEIF(KBSUBT == NBERST07)        THEN
    KCDTYP = NSCAT6

!*          6.8                  - NOT KNOWN BUFR SUBTYPE

  ELSE
    WRITE(KOUT,'(''0ERROR IN SUBROUTINE BUF2CMAT_NEW'')')
    WRITE(KOUT,'('' UNKNOWN BUFR SUBTYPE'')')
    WRITE(KOUT,'('' BUFR TYPE    = '',I10)') KBTYP
    WRITE(KOUT,'('' BUFR SUBTYPE = '',I10)') KBSUBT
    CALL ABOR1('SUBROUTINE BUF2CMAT_NEW')
  ENDIF
!*
!-----------------------------------------------------------------------

!*       7.             PAOB
!                       ----

ELSEIF(KBTYP == NBOTPAOB)            THEN
  KOBTYP = NPAOB

!*          7.1         (253,164) - PAOB

  IF(KBSUBT == NBPAST01)             THEN
    KCDTYP = NPABCD

!*          7.2                  - NOT KNOWN BUFR SUBTYPE

  ELSE
    WRITE(KOUT,'(''0ERROR IN SUBROUTINE BUF2CMAT_NEW'')')
    WRITE(KOUT,'('' UNKNOWN BUFR SUBTYPE'')')
    WRITE(KOUT,'('' BUFR TYPE    = '',I10)') KBTYP
    WRITE(KOUT,'('' BUFR SUBTYPE = '',I10)') KBSUBT
    CALL ABOR1('SUBROUTINE BUF2CMAT_NEW')
  ENDIF
!*
!-----------------------------------------------------------------------


!*       8.             SMOS
!                       ----

ELSEIF(KBTYP == NBOTSMOS)            THEN
  KOBTYP = NSATEM

!*          8.1         (30,203) - SMOS

  IF(KBSUBT == NBSMOS01)             THEN
    KCDTYP = NSMOS

!*          8.2                  - NOT KNOWN BUFR SUBTYPE

  ELSE
    WRITE(KOUT,'(''0ERROR IN SUBROUTINE BUF2CMAT_NEW'')')
    WRITE(KOUT,'('' UNKNOWN BUFR SUBTYPE'')')
    WRITE(KOUT,'('' BUFR TYPE    = '',I10)') KBTYP
    WRITE(KOUT,'('' BUFR SUBTYPE = '',I10)') KBSUBT
    CALL ABOR1('SUBROUTINE BUF2CMAT_NEW')
  ENDIF
!*
!-----------------------------------------------------------------------

!*       10.             GROUND-BASED RADAR (ECMWF)
!                       --------------------------

ELSEIF(KBTYP == NBOTRADA)            THEN
  KOBTYP = NGBRAD

!*          10.1         RADAR RAIN RATE (ECMWF)

  IF(KBSUBT == NBRADRR)              THEN
    KCDTYP = NRADRR

!*          10.2                  - NOT KNOWN BUFR SUBTYPE

  ELSE
    WRITE(KOUT,'(''0ERROR IN SUBROUTINE BUF2CMAT_NEW'')')
    WRITE(KOUT,'('' UNKNOWN BUFR SUBTYPE'')')
    WRITE(KOUT,'('' BUFR TYPE    = '',I10)') KBTYP
    WRITE(KOUT,'('' BUFR SUBTYPE = '',I10)') KBSUBT
    CALL ABOR1('SUBROUTINE BUF2CMAT_NEW')
  ENDIF

!*
!-----------------------------------------------------------------------



!        11.             ERROR HANDLING
!                       --------------

ELSE

!*          11.1         UNKNOWN BUFR TYPE AND SUBTYPE

  WRITE(KOUT,'(''0ERROR IN SUBROUTINE BUF2CMAT_NEW'')')
  WRITE(KOUT,'('' UNKNOWN BUFR TYPE OR SUBTYPE'')')
  WRITE(KOUT,'('' BUFR TYPE    = '',I10)') KBTYP
  WRITE(KOUT,'('' BUFR SUBTYPE = '',I10)') KBSUBT
  CALL ABOR1('SUBROUTINE BUF2CMAT_NEW')
ENDIF
!*
!-----------------------------------------------------------------------

!        12.            RETURN
!                       ------

RETURN
END SUBROUTINE BUF2CMAT_NEW
