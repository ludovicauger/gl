SUBROUTINE WDHLIS(KREPON, CDGRIL, KOPZON, KCORSG, CDMODL, KTADAT, PECHEA,&
            & CDPARM, CDTNIV, KNIVAU, PCHAMP, KDILON, KDILAT, KNELIS, KCODCH)

USE RGB_MODULE

IMPLICIT NONE

!**** *WDHLIS*  - FINDS AND DECODES GRIB PRODUCT(S) ON FILE(S) FOR A LIST
!

!        EXPLICIT ARGUMENTS
!        --------------------

INTEGER (KIND=JPIM) :: KREPON         ! input/output: if KREPON=0 in input,
                                      !  any encountered error will stop the prg
                                      !  if not, an error code will be generated
                                      !  in KCODCH in case of error on a
                                      !  parameter and KREPON will be negative
                                      !  on output. If no error, KREPON will
                                      !  contain the number of returned fields
CHARACTER(LEN=JPMAXLGRINA) :: CDGRIL  ! input: symbolic name of the grid
INTEGER (KIND=JPIM) :: KOPZON         ! input: grid option (entire/sub-grid)
INTEGER (KIND=JPIM) :: KCORSG(6)      ! input: array describing the possible
                                      !        subgrid
CHARACTER(LEN=JPMAXLMODNA) :: CDMODL(KNELIS)
                                      ! input: symbolic names of the model
INTEGER (KIND=JPIM) :: KTADAT(4,KNELIS)
                                      ! input: reference dates (AAAA,MM,JJ,mmHH)
                                      !        (mmHH = hour + 100*minutes)
REAL (KIND=JPRB) :: PECHEA(KNELIS)    ! input: timesteps
CHARACTER(LEN=JPMAXLPARNA) :: CDPARM(KNELIS)
                                      ! input: symbolic names of the parameters
CHARACTER(LEN=JPMAXLLEVNA) :: CDTNIV(KNELIS)
                                      ! input: symbolic names of the levels
INTEGER (KIND=JPIM) :: KNIVAU(KNELIS) ! input: level values
REAL (KIND=JPRB) :: PCHAMP(KDILON,KDILAT,KNELIS)
                                      ! output: extracted decoded fields
INTEGER (KIND=JPIM) :: KDILON         ! input: first dim of PCHAMP (longitudes)
INTEGER (KIND=JPIM) :: KDILAT         ! input: second dim of PCHAMP (latitudes)
INTEGER (KIND=JPIM) :: KNELIS         ! input: asked fields number
INTEGER (KIND=JPIM) :: KCODCH(KNELIS) ! output: 0 if the field has been
                                      !           extracted
                                      !         -1 if not

!     EXTERNALS.
!     ----------

INTEGER  PBGGET, PBGLENG, PBGBFIND
EXTERNAL PBGGET, PBGLENG, PBGBFIND

EXTERNAL RGB_INIT, RGB_GRID, GRIBEX, RGB_MODCTRL
EXTERNAL RGB_GRIDCTRL1, RGB_GRIDCTRL2

!     AUTHOR.
!     -------
!        Denis Paradis Meteo France, DSI/DEV

!     MODIFICATIONS.
!     --------------
!        ORIGINAL      :2003-02-04
!                      :2004-02-13  gaussian, spectral and spaceview grids
!                                   introduction (NGRIDDES 2nd dim -> 13)
!     ------------------------------------------------------------------

!
! Local parameters/variables for GRIBEX calling
!

! minute and hour of the reference dates
INTEGER (KIND=JPIM) :: IMINUTE(KNELIS), IHOUR(KNELIS)
INTEGER ILENP, IWORD, IRET
INTEGER ISEC0(2), ISEC1(JPSEC1), ISEC2(JPSEC2), ISEC3(2)
INTEGER ISEC4(JPSEC4)

REAL(KIND=JPRB) :: ZSEC2(10+2*(JPXNIV+1)), ZSEC3(2)
REAL(KIND=JPRB), ALLOCATABLE :: ZSEC4(:,:)

CHARACTER*1 CLOPER
 
! Local variables for PBGBFIND
!
INTEGER (KIND=JPIM), ALLOCATABLE  :: INBUFF(:) 
INTEGER IN, INEXT, ILENOUT, ILENB, ILENBYTES
INTEGER ISIZE, ILIST(35)

!
! Other local variables
!
INTEGER ITEMP, ILOOP, ITABPAR
INTEGER INELIS, IFILE, IDUREE, IECHEA1, IECHEA2
INTEGER ILAT1, ILAT2, ILON1, ILON2, INIVAU1, INIVAU2
INTEGER IGRIDNB, IMODENB(KNELIS), IPARANB(KNELIS), ILEVENB(KNELIS)
LOGICAL LLPRESENT, LLSTOP, LLANALYSE(KNELIS)
CHARACTER*128 CLINFILE

!
!
!  1/  INITIALIZATIONS
!
!
! configuration of the RGB software:

#ifdef DEBUG
WRITE(*,*) '----------------'
WRITE(*,*) 'RGB_WDHLIS: CALL'
WRITE(*,*) '----------------'
#endif

KCODCH = -1
LLSTOP = .FALSE.
IF ( KREPON.EQ.0 ) LLSTOP=.TRUE.  ! Stop as soon as an error is encountered

CALL RGB_INIT(IRET)
IF (IRET.LT.0) THEN
  WRITE(*,*) 'RGB_WDHLIS: PROBLEM WITH INITIALISATION PHASE !!!'
  WRITE(*,*) ''
  WRITE(*,*) '            -------------------------'
  WRITE(*,*) 'RGB_WDHLIS:  NO DATA IS RETURNED !!!'
  WRITE(*,*) '            -------------------------'
  IF ( LLSTOP ) STOP 99
  KREPON = -1
  RETURN
ENDIF

CLOPER = 'D'
!
!
! 2/  CONTROL OF THE REQUEST AND INDEXES INITIALIZATION
!
!

#ifdef DEBUG
print *
print *,'CDGRIL = ',CDGRIL
print *,'CDMODL = ',CDMODL
print *,'CDPARM = ',CDPARM
print *,'CDTNIV = ',CDTNIV
print *,'KOPZON = ',KOPZON
print *,'KCORSG = ',KCORSG
print *,'KTADAT = ',KTADAT
print *,'PECHEA = ',PECHEA
print *,'KNIVAU = ',KNIVAU
print *,'KNELIS = ',KNELIS
#endif

IF (KOPZON.LT.0 .OR. KOPZON.GT.2) THEN
  WRITE(*,*) 'RGB_WDHLIS: YOUR ARGUMENT KOPZON = ',KOPZON,' IS NOT REFERENCED'
  WRITE(*,*) ''
  WRITE(*,*) '            -------------------------'
  WRITE(*,*) 'RGB_WDHLIS:  NO DATA IS RETURNED !!!'
  WRITE(*,*) '            -------------------------'
  IF ( LLSTOP ) STOP 99
  KREPON = -1
  KCODCH = -1
  RETURN
ENDIF
  
LLPRESENT=.FALSE.
DO INELIS=1,KNELIS
  IMINUTE(INELIS) = KTADAT(4,INELIS)/100
  IHOUR(INELIS)   = KTADAT(4,INELIS) - IMINUTE(INELIS)*100
  IF (KTADAT(1,INELIS).LT.1950 .OR. KTADAT(1,INELIS).GT.2100) LLPRESENT=.TRUE.
  IF (KTADAT(2,INELIS).LT.1    .OR. KTADAT(2,INELIS).GT.12  ) LLPRESENT=.TRUE.
  IF (KTADAT(3,INELIS).LT.1    .OR. KTADAT(3,INELIS).GT.31  ) LLPRESENT=.TRUE.
  IF (IHOUR(INELIS)   .LT.0    .OR. IHOUR(INELIS)   .GT.23  ) LLPRESENT=.TRUE.
  IF (IMINUTE (INELIS).LT.0    .OR. IMINUTE(INELIS) .GT.59  ) LLPRESENT=.TRUE.
  IF (LLPRESENT) THEN
    WRITE(*,*) 'RGB_WDHLIS: YOUR ARGUMENT KTADAT (AAAA,MM,JJ,mmHH)= ',&
    &           (KTADAT(ILOOP,INELIS),ILOOP=1,4)
    WRITE(*,*) '            IS OUT OF RANGE !'
    WRITE(*,*) '(  1950 =< year   =< 2100  ;  0 =< hour =< 23 )'
    WRITE(*,*) '( and 0 =< minute =< 59                       )'
    WRITE(*,*) ''
    WRITE(*,*) '            -------------------------'
    WRITE(*,*) 'RGB_WDHLIS:  NO DATA IS RETURNED !!!'
    WRITE(*,*) '            -------------------------'
    IF ( LLSTOP ) STOP 99
    KCODCH(INELIS) = -9
  ENDIF
ENDDO

DO INELIS=1,KNELIS
  IF (PECHEA(INELIS).LT.0) THEN
    WRITE(*,*) 'RGB_WDHLIS: YOUR ARGUMENT PECHEA(',INELIS,') = ',&
    &          PECHEA(INELIS),' IS NEGATIVE !'
    WRITE(*,*) ''
    WRITE(*,*) '            -------------------------'
    WRITE(*,*) 'RGB_WDHLIS:  NO DATA IS RETURNED !!!'
    WRITE(*,*) '            -------------------------'
    IF ( LLSTOP ) STOP 99
    KCODCH(INELIS) = -9
  ENDIF
ENDDO

IF (KDILON.LT.0 .OR. KDILON.GT.JPXLON) THEN
  WRITE(*,*) 'RGB_WDHLIS: YOUR ARGUMENT KDILON = ',KDILON,' IS OUT OF RANGE'
  WRITE(*,*) '            THE RANGE IS GIVEN IN MODULE RGB_MODULE: 1->',JPXLON
  WRITE(*,*) ''
  WRITE(*,*) '            -------------------------'
  WRITE(*,*) 'RGB_WDHLIS:  NO DATA IS RETURNED !!!'
  WRITE(*,*) '            -------------------------'
  IF ( LLSTOP ) STOP 99
  KREPON = -1
  KCODCH = -1
  RETURN
ENDIF

IF (KDILAT.LT.0 .OR. KDILAT.GT.JPXLAT) THEN
  WRITE(*,*) 'RGB_WDHLIS: YOUR ARGUMENT KDILAT = ',KDILAT,' IS OUT OF RANGE'
  WRITE(*,*) '            THE RANGE IS GIVEN IN MODULE RGB_MODULE: 1->',JPXLAT
  WRITE(*,*) ''
  WRITE(*,*) '            -------------------------'
  WRITE(*,*) 'RGB_WDHLIS:  NO DATA IS RETURNED !!!'
  WRITE(*,*) '            -------------------------'
  IF ( LLSTOP ) STOP 99
  KREPON = -1
  KCODCH = -1
  RETURN
ENDIF

LLPRESENT=.FALSE.
DO ILOOP = 1,NBGRID
  IF ( TRIM(CDGRIL).EQ.TRIM(CCNGRID(ILOOP)) ) THEN
    LLPRESENT=.TRUE.
    IGRIDNB=ILOOP
    EXIT
  ENDIF
ENDDO
IF (.NOT.LLPRESENT) THEN
  WRITE(*,*) 'RGB_WDHLIS: YOUR GRID ',TRIM(CDGRIL),' IS NOT REFERENCED'
  WRITE(*,*) ''
  WRITE(*,*) '            -------------------------'
  WRITE(*,*) 'RGB_WDHLIS:  NO DATA IS RETURNED !!!'
  WRITE(*,*) '            -------------------------'
  IF ( LLSTOP ) STOP 99
  KREPON = -1
  KCODCH = -1
  RETURN
ENDIF
SELECT CASE (NGRIDDES(IGRIDNB,1))
!
! lat-lon grids
CASE (0, 10, 20, 30)
  IF (KOPZON.EQ.0 ) THEN
    IF (      KDILON.NE.NGRIDDES(IGRIDNB,3) &
     &   .OR. KDILAT.NE.NGRIDDES(IGRIDNB,2) ) THEN
      WRITE(*,*) 'RGB_WDHLIS: YOUR GRID DIMENSIONS (KDILON,KDILAT)=',&
       &          KDILON,KDILAT
      WRITE(*,*) '            DO NOT FIT WITH DEFINITION IN namelist_rgb :',&
       &          NGRIDDES(IGRIDNB,3), NGRIDDES(IGRIDNB,2)
      WRITE(*,*) '            -------------------------'
      WRITE(*,*) 'RGB_WDHLIS:  NO DATA IS RETURNED !!!'
      WRITE(*,*) '            -------------------------'
      IF ( LLSTOP ) STOP 99
      KREPON = -1
      KCODCH = -1
      RETURN
    ENDIF
  ELSE
    IF ( (KCORSG(1)+(KDILAT-1)*KCORSG(5)) .NE. KCORSG(2) .OR. &
       & (KCORSG(3)+(KDILON-1)*KCORSG(6)) .NE. KCORSG(4) ) THEN
      WRITE(*,*) 'RGB_WDHLIS: YOUR LON,LAT NUMBER (KDILON,KDILAT)=',&
       &          KDILON,KDILAT
      WRITE(*,*) '            DO NOT FIT WITH SUB-GRID DEFINITION,',&
       &         ' KCORSG(1:6) :',KCORSG(1:6)
      WRITE(*,*) '            -------------------------'
      WRITE(*,*) 'RGB_WDHLIS:  NO DATA IS RETURNED !!!'
      WRITE(*,*) '            -------------------------'
      IF ( LLSTOP ) STOP 99
      KREPON = -1
      KCODCH = -1
      RETURN
    ENDIF
  ENDIF
!
! all grids but lat-lon grids
CASE DEFAULT
  IF (KOPZON.NE.0 ) THEN
    WRITE(*,*) 'RGB_WDHLIS: ERROR!! For the grid ',TRIM(CDGRIL),' which is not lat-lon'
    WRITE(*,*) '            you can not asked a sub-grid or a sub-area (KOPZON=',KOPZON,')'
    WRITE(*,*) '            KOPZON must be equal to 0'
    WRITE(*,*) ''
    WRITE(*,*) '            -------------------------'
    WRITE(*,*) 'RGB_WDHLIS:  NO DATA IS RETURNED !!!'
    WRITE(*,*) '            -------------------------'
    IF ( LLSTOP ) STOP 99
    KREPON = -1
    KCODCH = -1
    RETURN
  ENDIF
  IF ( KDILAT*KDILON.NE.NGRIDDES(IGRIDNB,2)*NGRIDDES(IGRIDNB,3) ) THEN
    WRITE(*,*) 'RGB_WDHLIS: YOUR GRID DIMENSIONS KDILON,KDILAT = ',&
     &          KDILON,KDILAT
    WRITE(*,*) '            DO NOT FIT WITH DEFINITION IN namelist_rgb :',&
     &          NGRIDDES(IGRIDNB,3), NGRIDDES(IGRIDNB,2)
    WRITE(*,*) '            -------------------------'
    WRITE(*,*) 'RGB_WDHLIS:  NO DATA IS RETURNED !!!'
    WRITE(*,*) '            -------------------------'
    IF ( LLSTOP ) STOP 99
    KREPON = -1
    KCODCH = -1
    RETURN
  ENDIF
END SELECT

!
! Initialization of ILAT1, ILAT2, ILON1, ILON2
!
SELECT CASE (NGRIDDES(IGRIDNB,1))
!
! lat-lon or gaussian grids
CASE (0, 10, 20, 30, 4, 14, 24, 34)
!
! The grid points are placed from West to East (West longitudes are negative)
! and from North to South (South latitudes are negative) in a data-field.
! But for the grid definition, the min is the SW point, and the max the NE point
! As a consequence, in the grid definition, max is always greater than min
! (for the latitudes and the longitudes).
!
! RGB_GRID computes (ILAT1, ILAT2, ILON1, ILON2) the first and last lat/lon
! of the data_fields (North to South and  West to East)

  CALL RGB_GRID(KOPZON, KCORSG, IGRIDNB, ILAT1, ILAT2, ILON1, ILON2, KREPON)
  IF (KREPON.NE.0) THEN
    WRITE(*,*) 'RGB_WDHLIS: YOUR GRID DEFINITION IS ERRONEOUS !!'
    WRITE(*,*) '            grid number = ',IGRIDNB
    WRITE(*,*) ''
    WRITE(*,*) '            ---------------------'
    WRITE(*,*) 'RGB_WDHLIS:  NO DATA IS RETURNED  '
    WRITE(*,*) '            ---------------------'
    IF ( LLSTOP ) STOP 99
    KREPON = -1
    KCODCH = -1
    RETURN
  ENDIF
!
! all grids but lat-lon and gaussian grids
CASE DEFAULT
  ILAT1=0
  ILAT2=0
  ILON1=0
  ILON2=0

END SELECT

DO INELIS = 1,KNELIS

  LLPRESENT=.FALSE.
  DO ILOOP = 1,NBMODE
    IF ( TRIM(CDMODL(INELIS)).EQ.TRIM(CCNMODE(ILOOP)) ) THEN
      LLPRESENT=.TRUE.
      IMODENB(INELIS)=ILOOP
      EXIT
    ENDIF
  ENDDO
  IF (.NOT.LLPRESENT) THEN
    WRITE(*,*) 'RGB_WDHLIS: YOUR MODEL ',CDMODL(INELIS),' IS NOT REFERENCED'
    WRITE(*,*) ''
    WRITE(*,*) '            ---------------------'
    WRITE(*,*) 'RGB_WDHLIS:  NO DATA IS RETURNED  FOR FIELD NB ',INELIS,' !'
    WRITE(*,*) '            ---------------------'
    IF ( LLSTOP ) STOP 99
    KCODCH(INELIS) = -9
    CYCLE
  ENDIF
  LLANALYSE(INELIS)=.FALSE.
  IF (CCNMODE(IMODENB(INELIS))(1:1).EQ.'A') LLANALYSE(INELIS)=.TRUE.

  LLPRESENT=.FALSE.
  DO ILOOP = 1,NBPARA
    IF ( TRIM(CDPARM(INELIS)).EQ.TRIM(CCNPARA(ILOOP)) ) THEN
      LLPRESENT=.TRUE.
      IPARANB(INELIS)=ILOOP
      EXIT
    ENDIF
  ENDDO
  IF (.NOT.LLPRESENT) THEN
    WRITE(*,*) 'RGB_WDHLIS:  PARAMETER ',CDPARM(INELIS),' IS NOT REFERENCED'
    WRITE(*,*) ''
    WRITE(*,*) '            ---------------------'
    WRITE(*,*) 'RGB_WDHLIS:  NO DATA IS RETURNED  FOR FIELD NB ',INELIS,' !'
    WRITE(*,*) '            ---------------------'
    IF ( LLSTOP ) STOP 99
    KCODCH(INELIS) = -9
    CYCLE
  ENDIF

  LLPRESENT=.FALSE.
  DO ILOOP = 1,NBLEVE
    IF ( TRIM(CDTNIV(INELIS)).EQ.TRIM(CCNLEVE(ILOOP)) ) THEN
      LLPRESENT=.TRUE.
      ILEVENB(INELIS)=ILOOP
      EXIT
    ENDIF
  ENDDO
  IF (.NOT.LLPRESENT) THEN
    WRITE(*,*) 'RGB_WDHLIS:  LEVEL TYPE ',CDTNIV(INELIS),' IS NOT REFERENCED'
    WRITE(*,*) ''
    WRITE(*,*) '            ---------------------'
    WRITE(*,*) 'RGB_WDHLIS:  NO DATA IS RETURNED  FOR FIELD NB ',INELIS,' !'
    WRITE(*,*) '            ---------------------'
    IF ( LLSTOP ) STOP 99
    KCODCH(INELIS) = -9
    CYCLE
  ENDIF
ENDDO

SELECT CASE (NGRIDDES(IGRIDNB,1))
!
! spectral field
CASE (50, 60, 70, 80)
  ALLOCATE(ZSEC4(1,JPXLAT))
  ILENP = JPXLAT
!
! all fields but spectral ones
CASE DEFAULT
  ALLOCATE(ZSEC4(KDILON,KDILAT))
  ILENP = KDILON * KDILAT
END SELECT

!
!
! 3/  LOOP ON AVAILABLE GRIB FILES, ASKED FIELDS, suitable couples (tab,param)
!             and GRIB products on a file
!
!

!
! 3-1/ LOOP ON AVAILABLE GRIB FILES
!

DO IFILE = 1,NBFICH
  CLINFILE = CCNFICH(IFILE)

#ifdef DEBUG
  print *,'Fichier : ',CLINFILE
  print *
#endif

!
! 3-2/ LOOP ON THE ASKED FIELDS (INELIS = 1,KNELIS)
!

  DO INELIS = 1,KNELIS

    IF (KCODCH(INELIS).EQ.-9) CYCLE  ! The request has already been considered
!                                      as invalid
    IF (KCODCH(INELIS).EQ.0) CYCLE  ! The field has already been found
#ifdef DEBUG
    print *
    print *,'RECHERCHE DU CHAMP NUM : ',INELIS
    print *
    print *,' (parametre : ',CDPARM(INELIS),' )'
    print *
    print *,' IGRIDNB, IMODENB(INELIS), IPARANB(INELIS), ILEVENB(INELIS) = ',&
           &  IGRIDNB, IMODENB(INELIS), IPARANB(INELIS), ILEVENB(INELIS)
    print *
#endif

!
! Initialization of the list of field characteristics ILIST
!
    ILIST = -1    ! -1 is the wild card (all value is accepted)
 
! level: we have to distinguish the various type of level indicator ISEC1(7)
    SELECT CASE (NLEVEDES(ILEVENB(INELIS)))
    CASE (101, 104, 106, 108, 110, 112, 114, 116)
! Layer type level => KNIVAU contains 2 values INIVAU1 the top
! and INIVAU2 the bottom ( KNIVAU = INIVAU1*1000 + INIVAU2 )
      INIVAU1 = KNIVAU(INELIS)/1000
      INIVAU2 = KNIVAU(INELIS) - 1000*INIVAU1
    CASE DEFAULT
      ILIST(2) = KNIVAU(INELIS)
      INIVAU1 = -1
      INIVAU2 = -1
    END SELECT
! date : YYYYMMDD
    ILIST(3) = KTADAT(1,INELIS)*10000 + KTADAT(2,INELIS)*100 + KTADAT(3,INELIS)
! time : HHMM
    ILIST(4) = IHOUR(INELIS) * 100 + IMINUTE(INELIS)
!
! timestep
!
!
! We have the possibility to asked a non cumulated value for the parameter
! by adding a duration in PECHEA: PECHEA = IECHEA + 1000*IDUREE
! If IDUREE .ne. 0 then the asked value is cumulated between IECHEA-IDUREE
! and IECHEA instead of between 0 and IECHEA.
!
    IDUREE = NINT( PECHEA(INELIS) / 1000.)
    LLPRESENT=.FALSE.
    IF (IDUREE.GE.1) THEN
! In this case, the time range indicator ISEC1(18) must be special!
      IF (NPARATIM(IPARANB(INELIS)).GT.1 .AND. &
         &NPARATIM(IPARANB(INELIS)).LT.120) THEN
        IECHEA2 = NINT( PECHEA(INELIS) ) - IDUREE*1000
        IECHEA1 = IECHEA2 - IDUREE
        LLPRESENT=.TRUE.
        IF (IECHEA1.LT.0) LLPRESENT=.FALSE.
      ENDIF
    ELSE
      IECHEA2 = NINT( PECHEA(INELIS) )
      IECHEA1 = 0
      LLPRESENT=.TRUE.
    ENDIF
    IF (.NOT.LLPRESENT) THEN
      WRITE(*,*) 'RGB_WDHLIS:  INCOHERENCY BETWEEN PECHEA(',INELIS,') = ',&
      &          PECHEA(INELIS)
      WRITE(*,*) '             AND NPARATIM(',IPARANB(INELIS),') = ',&
      &          NPARATIM(IPARANB(INELIS))
      IF (IDUREE.NE.0) WRITE(*,*) '             (IDUREE=',IDUREE,')'
      WRITE(*,*) ''
      WRITE(*,*) '            ---------------------'
      WRITE(*,*) 'RGB_WDHLIS:  NO DATA IS RETURNED'
      WRITE(*,*) '            ---------------------'
      IF ( LLSTOP ) STOP 99
      KCODCH(INELIS) = -9
      CYCLE
    ENDIF
! Timestep for a simple forecast or an (initialized or not) analysis
IF ( NPARATIM(IPARANB(INELIS)).EQ.0 .OR. NPARATIM(IPARANB(INELIS)).EQ.1 ) THEN
  ILIST(5) = IECHEA2
! Timestep for a product with valid time ranging between ref time + IECHEA1
!                                                    and ref time + IECHEA2
ELSEIF (NPARATIM(IPARANB(INELIS)).EQ.2) THEN
  ILIST(5) = IECHEA2*10000 + IECHEA1
ENDIF
!
! data representation type:
    ILIST(9) = NGRIDDES(IGRIDNB,1)
! level type
    ILIST(10)= NLEVEDES(ILEVENB(INELIS))
!
! grid selection
    SELECT CASE (NGRIDDES(IGRIDNB,1))
!
! lat-lon grids
    CASE (0, 10, 20, 30)
! Number of points along a parallel Ni
      ILIST(13)= KDILON
! Number of points along a meridian Nj
      ILIST(14)= KDILAT
! i direction increment (zonal or Delta longitude)
      IF (KOPZON.EQ.0 .OR. KOPZON.EQ.1) THEN
        ILIST(19)= NGRIDDES(IGRIDNB,9)
      ELSE
        ILIST(19)= KCORSG(6)
      ENDIF
! j direction increment (meridian or Delta latitude)
      IF (KOPZON.EQ.0 .OR. KOPZON.EQ.1) THEN
        ILIST(20)= NGRIDDES(IGRIDNB,8)
      ELSE
        ILIST(20)= KCORSG(5)
      ENDIF
! Regular grid
      ILIST(23)=0
!
! gaussian grid
    CASE (4, 14, 24, 34)
!
! Regular grid
      IF (NGRIDDES(IGRIDNB,9).EQ.0) THEN
! Number of points along a parallel Ni
        ILIST(13)= KDILON
! Number of points along a meridian Nj
        ILIST(14)= KDILAT
! Regular grid
        ILIST(23)=0
!
! Reduced grid
      ELSE
! Number of points along a meridian Nj
        ILIST(14)= 2 * NGRIDDES(IGRIDNB,8)
! Reduced grid
        ILIST(23)=1
      ENDIF
!
! space view
    CASE (90)
! Number of points along a parallel Ni
      ILIST(13)= KDILON
! Number of points along a meridian Nj
      ILIST(14)= KDILAT
    END SELECT

#ifdef DEBUG
    print *,' ILIST(1:10) = ',ILIST(1:10)
    print *,' ILIST(11:20) = ',ILIST(11:20)
    print *
#endif

!
! 3-3/ LOOP on suitable couples (table nb,parameter nb)
!
    DO ITABPAR = 1,JPXNTABPAR

! Is there still some valid parameter descriptors?
      IF ( NPARADES(IPARANB(INELIS),1,ITABPAR).EQ.-1 .OR. &
         & NPARADES(IPARANB(INELIS),2,ITABPAR).EQ.-1 ) CYCLE
    
#ifdef DEBUG
      print *,'test of couple (tab,par) number : ',ITABPAR
      print *,'table = ',NPARADES(IPARANB(INELIS),1,ITABPAR),&
             & ' , param = ',NPARADES(IPARANB(INELIS),2,ITABPAR)
#endif

! tttppp, where ttt=table number, and ppp=parameter number in the table
      ILIST(1) = NPARADES(IPARANB(INELIS),1,ITABPAR)*1000 + &
               & NPARADES(IPARANB(INELIS),2,ITABPAR)

!
! 3-4/ Infinite LOOP on GRIB products of the file
!
      IN = 0   ! Index for the GRIB products in the file CLINFILE
      DO
        INEXT = PBGBFIND(CLINFILE, ILIST, IN)  ! Position of the next suitable
!                                            GRIB product in the file CLINFILE.
        IF ( INEXT.LT.0 ) THEN
#ifdef DEBUG
          WRITE (*,*)
          WRITE (*,*) 'RGB_WDHLIS: EOF on ',CLINFILE
          WRITE (*,*)
#endif
          EXIT
        ENDIF

!
! Allocate buffer to stock GRIB field
!
        ISIZE = PBGLENG(CLINFILE,INEXT)  ! size in byte of the GRIB product
        IF (ISIZE.EQ.-1) THEN
          WRITE (*,*) 'RGB_WDHLIS: PROBLEM WITH PBGLENG, FIELD NUMBER :',&
          &            INEXT
          WRITE (*,*) '            IS LESS THAN 1 OR GREATER THAN THE NUMBER'
          WRITE (*,*) '            OF PRODUCTS IN THE FILE : ',CLINFILE
          WRITE (*,*) ''
          IF (LLSTOP) STOP 99
          IN = INEXT
          CYCLE
        ENDIF
        ILENB = ISIZE / JPIM + 1
        ILENBYTES = ILENB * JPIM
        IF (ALLOCATED(INBUFF)) DEALLOCATE(INBUFF)
        ALLOCATE(INBUFF(ILENB))

!
! Read field
!
        ILENOUT = PBGGET(CLINFILE, INBUFF, ILENBYTES, INEXT)
        IF ( ILENOUT.LT.0) THEN
          WRITE (*,*) 'RGB_WDHLIS: PROBLEM WITH PBGGET IN READING FIELD'
          WRITE (*,*) '            FOR PARAMETER = ',CDPARM(INELIS)
          WRITE (*,*) '            CLINFILE, ILENBYTES, INEXT = ',&
          &                        CLINFILE, ILENBYTES, INEXT
          IF (LLSTOP) STOP 99
          IN = INEXT
          CYCLE
        ENDIF
!
! Decoding of the extracted field
!
        ISEC3(2) = MMASK
        ZSEC3(2) = XMASK
        IRET = -1
        CALL GRIBEX(ISEC0,ISEC1,ISEC2,ZSEC2,ISEC3,ZSEC3,ISEC4,&
                   &ZSEC4,ILENP,INBUFF,ILENB,IWORD,&
                   &CLOPER,IRET)
        IF (IRET.EQ.-2 .OR. IRET.EQ.-4 .OR. IRET.EQ.-6) THEN
          WRITE (*,*) ''
          WRITE (*,*) '----------'
          WRITE (*,*) 'RGB_WDHLIS: Information: GRIBEX has decoded data with a mask'
          WRITE (*,*) '            missing data points have the value ',XMASK
          WRITE (*,*) '            for parameter = ',CDPARM(INELIS),' on file ',CLINFILE
          WRITE (*,*) '----------'
          WRITE (*,*) ''
        ELSEIF (IRET.LT.0) THEN
          WRITE (*,*) ''
          WRITE (*,*) '----------'
          WRITE (*,*) 'RGB_WDHLIS: Warning, GRIBEX has met problem num ',IRET
          WRITE (*,*) '            for parameter = ',CDPARM(INELIS),' on file ',CLINFILE
          WRITE (*,*) '            The corresponding data are not used'
          WRITE (*,*) '----------'
          WRITE (*,*) ''
          IN = INEXT
          CYCLE
        ELSEIF (IRET.GT.0) THEN
          WRITE (*,*) ''
          WRITE (*,*) '----------'
          WRITE (*,*) 'RGB_WDHLIS:   ERROR  num ',IRET,' during GRIBEX decoding'
          WRITE (*,*) '            for parameter = ',CDPARM(INELIS),' on file ',CLINFILE
          WRITE (*,*) '----------'
          WRITE (*,*) ''
          IF (LLSTOP) STOP 99
          IN = INEXT
          CYCLE
        ENDIF
!
! Control the total number of data values in ZSEC4
!
        IF (ISEC4(1) .LE. 0) THEN
          WRITE (*,*) ''
          WRITE (*,*) '----------'
          WRITE (*,*) 'RGB_WDHLIS: WARNING, GRIBEX read a message containing no data'
          WRITE (*,*) '            for parameter = ',CDPARM(INELIS),' on file ',CLINFILE
          WRITE (*,*) '----------'
          WRITE (*,*) ''
          IN = INEXT
          CYCLE
        ELSE
          IF (ISEC4(1).NE.KDILON*KDILAT) THEN
            IN = INEXT
            CYCLE
          ENDIF
        ENDIF
!
! Control the model
!
        CALL RGB_MODCTRL(ITEMP, IMODENB(INELIS), &
        &                ISEC1(2),ISEC1(3),ISEC1(22))
        IF (ITEMP.EQ.-9)  THEN
          IF (LLSTOP) STOP 99
          IN = INEXT
          CYCLE
        ELSEIF (ITEMP.EQ.-1)  THEN
#ifdef DEBUG
          print *,'Modele ',CCNMODE(IMODENB(INELIS)),IMODENB(INELIS), &
          &       ' fit not :', ISEC1(2),ISEC1(3),ISEC1(22)
#endif
          IN = INEXT
          CYCLE
        ENDIF

!
! Control of the grid
!
!
! A/ Control of the first and last grid point
        SELECT CASE (NGRIDDES(IGRIDNB,1))
!
! lat-lon or gaussian grids only
        CASE (0, 10, 20, 30, 4, 14, 24, 34)
          CALL RGB_GRIDCTRL1 (ITEMP,ILAT1,ILAT2,ILON1,ILON2,&
          &      ISEC2(4),ISEC2(7),ISEC2(5),ISEC2(8),ISEC2(11))
          IF (ITEMP.EQ.-9)  THEN
            IF (LLSTOP) STOP 99
            IN = INEXT
            CYCLE
          ELSEIF (ITEMP.EQ.-1)  THEN
#ifdef DEBUG
            print *,'Grid ',ILAT1,ILAT2,ILON1,ILON2,' fit not :',&
            &       ISEC2(4),ISEC2(7),ISEC2(5),ISEC2(8),ISEC2(11)
#endif
            IN = INEXT
            CYCLE
          ENDIF
        END SELECT
!
! B/ Other grid controls
        CALL RGB_GRIDCTRL2 (ITEMP, IGRIDNB, ISEC2)

        IF (ITEMP.EQ.-9)  THEN
          IF (LLSTOP) STOP 99
          IN = INEXT
          CYCLE
        ELSEIF (ITEMP.EQ.-1)  THEN
#ifdef DEBUG
          print *,'Rejected grid: ISEC2 = ',ISEC2(1:17)
#endif
          IN = INEXT
          CYCLE
        ENDIF
#ifdef DEBUG
        print *,'Accepted grid : ',TRIM(CDGRIL)
#endif
!
! Control the timestep for other product than forecast (already done)
!
! (accumulation case for instance)
        IF (NPARATIM(IPARANB(INELIS)).GE.3 .AND. &
        &   NPARATIM(IPARANB(INELIS)).LE.119) THEN
          IF ( IECHEA1.NE.ISEC1(16) .OR. IECHEA2.NE.ISEC1(17) ) THEN
            IN = INEXT
            CYCLE
          ENDIF
#ifdef DEBUG
          print *,'timestep=accumulation on ',IDUREE,' hours'
#endif
        ENDIF
!
! Distinction between uninitialized analysis (ISEC1(16:18)=0,0,0)
!                 and initialized analysis (or forecast at 0h)
!                     (ISEC1(16:18)=0,0,1)
!
        IF ( IECHEA1.EQ.0 .AND. IECHEA2.EQ.0 ) THEN
          IF ( (ISEC1(18).EQ.1 .AND. LLANALYSE(INELIS) ) .OR. &
             & (ISEC1(18).EQ.0 .AND. .NOT.LLANALYSE(INELIS) ) ) THEN
#ifdef DEBUG
            print *,'ISEC1(18) = ',ISEC1(18),' and LLANALYSE(',&
            &       INELIS,') = ',LLANALYSE(INELIS),&
            &       '. So, this field is not kept'
#endif
            IN = INEXT
            CYCLE
          ENDIF
        ENDIF
!
! Control of the level in case of layer type
! (the other type is already controlled)
!
        IF (INIVAU1.NE.-1) THEN
          IF ( INIVAU1.NE.ISEC1(8) .OR. INIVAU2.NE.ISEC1(9) ) THEN
            IN = INEXT
            CYCLE
          ENDIF
#ifdef DEBUG
          print *,'top and bottom levels of the layer : ',INIVAU1,INIVAU2
#endif
        ENDIF
!
! This field is considered as FOUND !
!
!
! Copy decoded data ZSEC4 into PCHAMP(1:KDILON,1:KDILAT,INELIS)

        PCHAMP(1:KDILON,1:KDILAT,INELIS) = ZSEC4(1:KDILON,1:KDILAT)
        KCODCH(INELIS) = 0
#ifdef DEBUG
        print *,'champ numero ',INELIS,' extrait'
#endif
        EXIT
!
! End of the infinite loop on GRIB products of the file
!
      ENDDO
      IF (KCODCH(INELIS).EQ.0) EXIT
!
! End of loop on suitable couple (param nb, table,nb)  (ITABPAR = 1,JPXNTABPAR)
!
    ENDDO
!
! End of loop on asked fields         (INELIS = 1,KNELIS)
!
  ENDDO
!
! End of loop on available files containing GRIB       (IFILE = 1,NBFICH)
!
ENDDO

!
! 4/  Response code building
!

KREPON = 0
ITEMP  = 0
DO INELIS = 1,KNELIS
  IF (KCODCH(INELIS).EQ.0) THEN
    KREPON = KREPON + 1
  ELSE
    IF (KCODCH(INELIS).EQ.-9) ITEMP = 1
!   KCODCH(INELIS)=-1
  ENDIF
ENDDO
IF ( KREPON.NE.KNELIS) THEN
#ifdef DEBUG
  WRITE (*,*) '            -------  '
  WRITE (*,*) 'RGB_WDHLIS: CAUTION, only ',KREPON,' fields have been extracted'
  WRITE (*,*) '            -------  on the ',&
  &                        KNELIS,' fields that have been requested'
  WRITE (*,*)
!
! IF ( LLSTOP ) THEN
!   WRITE (*,*) 'RGB_WDHLIS: as KREPON=0 in input, these missing fields'
!   WRITE (*,*) '            lead to STOP the program.'
!   WRITE (*,*) '                   ------'
!   STOP 99
! ENDIF
#endif
  IF ( ITEMP.EQ.1) THEN
    WRITE (*,*) '            -------  '
    WRITE (*,*) 'RGB_WDHLIS:  ERROR  , at least one demand has had a severe pb !!!'
    WRITE (*,*) '            -------  '
    IF (LLSTOP) STOP 99   ! par prudence, car le STOP est deja fait normalement!
    KREPON=-1
    RETURN
  ENDIF
ENDIF
!
RETURN
END
