SUBROUTINE WDHDAT(KREPON, CDGRIL, KOPZON, KCORSG, CDMODL, KTADDE, KTADFI,&
                & KTADPA, PECHEA, CDPARM, CDTNIV, KNIVAU, PCHAMP, KDILON,&
                & KDILAT, KDIDAT, KCODCH)

USE RGB_MODULE

IMPLICIT NONE

!**** *WDHDAT*  - FINDS AND DECODES GRIB PRODUCT(S) ON FILE(S) FOR A DATES LIST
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
CHARACTER(LEN=JPMAXLMODNA) :: CDMODL  ! input: symbolic name of the model
INTEGER (KIND=JPIM) :: KTADDE(4)      ! input: first ref date (AAAA,MM,JJ,mmHH)
INTEGER (KIND=JPIM) :: KTADFI(4)      ! input: last  ref date (AAAA,MM,JJ,mmHH)
INTEGER (KIND=JPIM) :: KTADPA(2)      ! input: step between 2 dates (JJ,mmHH)
                                      !        (mmHH = hour + 100*minutes)
REAL (KIND=JPRB) :: PECHEA            ! input: timestep
CHARACTER(LEN=JPMAXLPARNA) :: CDPARM  ! input: symbolic name of the parameter
CHARACTER(LEN=JPMAXLLEVNA) :: CDTNIV  ! input: symbolic name of the level
INTEGER (KIND=JPIM) :: KNIVAU         ! input: level value
REAL (KIND=JPRB) :: PCHAMP(KDILON,KDILAT,KDIDAT)
                                      ! output: extracted decoded fields
INTEGER (KIND=JPIM) :: KDILON         ! input: first dim of PCHAMP (long nb)
INTEGER (KIND=JPIM) :: KDILAT         ! input: second dim of PCHAMP (lat nb)
INTEGER (KIND=JPIM) :: KDIDAT         ! input: third dim of PCHAMP (dates nb)
INTEGER (KIND=JPIM) :: KCODCH(KDIDAT) ! output: 0 if the field has been
                                      !           extracted
                                      !         -1 if not

!     EXTERNALS.
!     ----------

INTEGER  PBGGET, PBGLENG, PBGBFIND
EXTERNAL PBGGET, PBGLENG, PBGBFIND

EXTERNAL RGB_INIT, RGB_GRID, GRIBEX, RGB_MODCTRL
EXTERNAL RGB_GRIDCTRL1, RGB_GRIDCTRL2, RGB_DATES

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
INTEGER (KIND=JPIM) :: ITADDE(5)      ! first ref date (AAAA,MM,JJ,HH,mm)
INTEGER (KIND=JPIM) :: ITADFI(5)      ! last  ref date (AAAA,MM,JJ,HH,mm)
INTEGER (KIND=JPIM) :: ITADPA(3)      ! step between 2 dates (JJ,HH,mm)
INTEGER (KIND=JPIM) :: ILISTDAT(KDIDAT,5) ! list of the KDIDAT dates between
                                          ! ITADDE and ITADFI, every ITADPA
INTEGER ITEMP, ILOOP, ITABPAR
INTEGER IDATE, IFILE, ICOMPTEUR, IDUREE, IECHEA1, IECHEA2
INTEGER IGRIDNB, IMODENB, IPARANB, ILEVENB
INTEGER ILAT1, ILAT2, ILON1, ILON2, INIVAU1, INIVAU2
LOGICAL LLPRESENT, LLSTOP, LLANALYSE
CHARACTER*128 CLINFILE


!
!
!  1/  INITIALIZATIONS
!
!
#ifdef DEBUG
WRITE(*,*) '----------------'
WRITE(*,*) 'RGB_WDHDAT: CALL'
WRITE(*,*) '----------------'
#endif
! configuration of the RGB software:

KCODCH = -1
LLSTOP = .FALSE.
IF ( KREPON.EQ.0 ) LLSTOP=.TRUE.  ! Stop as soon as an error is encountered

CALL RGB_INIT(IRET)
IF (IRET.LT.0) THEN
  WRITE(*,*) 'RGB_WDHDAT: PROBLEM WITH INITIALISATION PHASE !!!'
  WRITE(*,*) ''
  WRITE(*,*) '            -------------------------'
  WRITE(*,*) 'RGB_WDHDAT:  NO DATA IS RETURNED !!!'
  WRITE(*,*) '            -------------------------'
  IF ( LLSTOP ) STOP 99
  KREPON = -1
  RETURN
ENDIF

ICOMPTEUR = 0

CLOPER = 'D'
!
!
! 2/  CONTROL OF THE REQUEST AND INDEXES INITIALIZATION
!
!

#ifdef DEBUG
WRITE(*,*) ''
print *,'CDGRIL = ',CDGRIL
print *,'CDMODL = ',CDMODL
print *,'CDPARM = ',CDPARM
print *,'CDTNIV = ',CDTNIV
print *,'KOPZON = ',KOPZON
print *,'KCORSG = ',KCORSG
print *,'KTADDE = ',KTADDE
print *,'KTADFI = ',KTADFI
print *,'KTADPA = ',KTADPA
print *,'PECHEA = ',PECHEA
print *,'KNIVAU = ',KNIVAU
print *,'KDILON = ',KDILON
print *,'KDILAT = ',KDILAT
print *,'KDIDAT = ',KDIDAT
#endif

IF (KOPZON.LT.0 .OR. KOPZON.GT.2) THEN
  WRITE(*,*) 'RGB_WDHDAT: YOUR ARGUMENT KOPZON = ',KOPZON,' IS NOT REFERENCED'
  WRITE(*,*) ''
  WRITE(*,*) '            -------------------------'
  WRITE(*,*) 'RGB_WDHDAT:  NO DATA IS RETURNED !!!'
  WRITE(*,*) '            -------------------------'
  IF ( LLSTOP ) STOP 99
  KREPON = -1
  KCODCH = -1
  RETURN
ENDIF
  
! Initialization of ITADDE, ITADFI and ITADPA
! from KTADDE, KTADFI and KTADPA in order to
! extracted the eventual minutes from KTADDE(4)
! KTADFI(4) or KTADPA(2) (element coded "mmHH"
! that is to say hour + 100*minutes)
!
ITADDE(1:3) = KTADDE(1:3)
ITADDE(5)   = KTADDE(4)/100
ITADDE(4)   = KTADDE(4) - ITADDE(5)*100
ITADFI(1:3) = KTADFI(1:3)
ITADFI(5)   = KTADFI(4)/100
ITADFI(4)   = KTADFI(4) - ITADFI(5)*100
ITADPA(1)   = KTADPA(1)
ITADPA(3)   = KTADPA(2)/100
ITADPA(2)   = KTADPA(2) - ITADPA(3)*100
LLPRESENT=.FALSE.
IF (ITADDE(1).LT.1950 .OR. ITADDE(1).GT.2100) LLPRESENT=.TRUE.
IF (ITADDE(2).LT.1    .OR. ITADDE(2).GT.12  ) LLPRESENT=.TRUE.
IF (ITADDE(3).LT.1    .OR. ITADDE(3).GT.31  ) LLPRESENT=.TRUE.
IF (ITADDE(4).LT.0    .OR. ITADDE(4).GT.23  ) LLPRESENT=.TRUE.
IF (ITADDE(5).LT.0    .OR. ITADDE(5).GT.59  ) LLPRESENT=.TRUE.
IF (LLPRESENT) THEN
  WRITE(*,*) 'RGB_WDHDAT: YOUR ARGUMENT KTADDE (AAAA,MM,JJ,mmHH)= ',&
  &           (KTADDE(ILOOP),ILOOP=1,4)
  WRITE(*,*) '            IS OUT OF RANGE !'
  WRITE(*,*) '( 1950 =< year =< 2100    ;    0 =< hour =< 23 )'
  WRITE(*,*) '( and 0 =< minute =< 59                        )'
  WRITE(*,*) ''
  WRITE(*,*) '            -------------------------'
  WRITE(*,*) 'RGB_WDHDAT:  NO DATA IS RETURNED !!!'
  WRITE(*,*) '            -------------------------'
  IF ( LLSTOP ) STOP 99
  KREPON = -1
  KCODCH = -1
  RETURN
ENDIF

LLPRESENT=.FALSE.
IF (ITADFI(1).LT.1950 .OR. ITADFI(1).GT.2100) LLPRESENT=.TRUE.
IF (ITADFI(2).LT.1    .OR. ITADFI(2).GT.12  ) LLPRESENT=.TRUE.
IF (ITADFI(3).LT.1    .OR. ITADFI(3).GT.31  ) LLPRESENT=.TRUE.
IF (ITADFI(4).LT.0    .OR. ITADFI(4).GT.23  ) LLPRESENT=.TRUE.
IF (ITADFI(5).LT.0    .OR. ITADFI(5).GT.59  ) LLPRESENT=.TRUE.
IF (LLPRESENT) THEN
  WRITE(*,*) 'RGB_WDHDAT: YOUR ARGUMENT KTADFI (AAAA,MM,JJ,mmHH)= ',&
  &           (KTADFI(ILOOP),ILOOP=1,4)
  WRITE(*,*) '            IS OUT OF RANGE !'
  WRITE(*,*) '( 1950 =< year =< 2100    ;   0 =< hour =< 23 )'
  WRITE(*,*) '( and 0 =< minute =< 59                       )'
  WRITE(*,*) ''
  WRITE(*,*) '            -------------------------'
  WRITE(*,*) 'RGB_WDHDAT:  NO DATA IS RETURNED !!!'
  WRITE(*,*) '            -------------------------'
  IF ( LLSTOP ) STOP 99
  KREPON = -1
  KCODCH = -1
  RETURN
ENDIF

IF (ITADPA(1).LT.0 .OR. ITADPA(2).LT.0 .OR. ITADPA(3).LT.0)&
   & THEN
  WRITE(*,*) 'RGB_WDHDAT: YOUR ARGUMENT KTADPA (JJ,mmHH)= ',&
  &           (KTADPA(ILOOP),ILOOP=1,2)
  WRITE(*,*) '            IS NEGATIVE !'
  WRITE(*,*) ''
  WRITE(*,*) '            -------------------------'
  WRITE(*,*) 'RGB_WDHDAT:  NO DATA IS RETURNED !!!'
  WRITE(*,*) '            -------------------------'
  IF ( LLSTOP ) STOP 99
  KREPON = -1
  KCODCH = -1
  RETURN
ENDIF

IF (PECHEA.LT.0) THEN
  WRITE(*,*) 'RGB_WDHDAT: YOUR ARGUMENT PECHEA = ',PECHEA,' IS NEGATIVE !'
  WRITE(*,*) ''
  WRITE(*,*) '            -------------------------'
  WRITE(*,*) 'RGB_WDHDAT:  NO DATA IS RETURNED !!!'
  WRITE(*,*) '            -------------------------'
  IF ( LLSTOP ) STOP 99
  KREPON = -1
  KCODCH = -1
  RETURN
ENDIF
  
IF (KDILON.LT.0 .OR. KDILON.GT.JPXLON) THEN
  WRITE(*,*) 'RGB_WDHDAT: YOUR ARGUMENT KDILON = ',KDILON,' IS OUT OF RANGE'
  WRITE(*,*) '            THE RANGE IS GIVEN IN MODULE RGB_MODULE: 1->',JPXLON
  WRITE(*,*) ''
  WRITE(*,*) '            -------------------------'
  WRITE(*,*) 'RGB_WDHDAT:  NO DATA IS RETURNED !!!'
  WRITE(*,*) '            -------------------------'
  IF ( LLSTOP ) STOP 99
  KREPON = -1
  KCODCH = -1
  RETURN
ENDIF

IF (KDILAT.LT.0 .OR. KDILAT.GT.JPXLAT) THEN
  WRITE(*,*) 'RGB_WDHDAT: YOUR ARGUMENT KDILAT = ',KDILAT,' IS OUT OF RANGE'
  WRITE(*,*) '            THE RANGE IS GIVEN IN MODULE RGB_MODULE: 1->',JPXLAT
  WRITE(*,*) ''
  WRITE(*,*) '            -------------------------'
  WRITE(*,*) 'RGB_WDHDAT:  NO DATA IS RETURNED !!!'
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
  WRITE(*,*) 'RGB_WDHDAT: YOUR GRID ',TRIM(CDGRIL),' IS NOT REFERENCED'
  WRITE(*,*) ''
  WRITE(*,*) '            -------------------------'
  WRITE(*,*) 'RGB_WDHDAT:  NO DATA IS RETURNED !!!'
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
      WRITE(*,*) 'RGB_WDHDAT: YOUR GRID DIMENSIONS (KDILON,KDILAT)=',&
       &          KDILON,KDILAT
      WRITE(*,*) '            DO NOT FIT WITH DEFINITION IN namelist_rgb :',&
       &          NGRIDDES(IGRIDNB,3), NGRIDDES(IGRIDNB,2)
      WRITE(*,*) '            -------------------------'
      WRITE(*,*) 'RGB_WDHDAT:  NO DATA IS RETURNED !!!'
      WRITE(*,*) '            -------------------------'
      IF ( LLSTOP ) STOP 99
      KREPON = -1
      KCODCH = -1
      RETURN
    ENDIF
  ELSE
    IF ( (KCORSG(1)+(KDILAT-1)*KCORSG(5)) .NE. KCORSG(2) .OR. &
       & (KCORSG(3)+(KDILON-1)*KCORSG(6)) .NE. KCORSG(4) ) THEN
      WRITE(*,*) 'RGB_WDHDAT: YOUR LON,LAT NUMBER (KDILON,KDILAT)=',&
       &          KDILON,KDILAT
      WRITE(*,*) '            DO NOT FIT WITH SUB-GRID DEFINITION,',&
       &         ' KCORSG(1:6) :',KCORSG(1:6)
      WRITE(*,*) '            -------------------------'
      WRITE(*,*) 'RGB_WDHDAT:  NO DATA IS RETURNED !!!'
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
    WRITE(*,*) 'RGB_WDHDAT: ERROR!! For the grid ',TRIM(CDGRIL),' which is not lat-lon'
    WRITE(*,*) '            you can not asked a sub-grid or a sub-area (KOPZON=',KOPZON,')'
    WRITE(*,*) '            KOPZON must be equal to 0'
    WRITE(*,*) ''
    WRITE(*,*) '            -------------------------'
    WRITE(*,*) 'RGB_WDHDAT:  NO DATA IS RETURNED !!!'
    WRITE(*,*) '            -------------------------'
    IF ( LLSTOP ) STOP 99
    KREPON = -1
    KCODCH = -1
    RETURN
  ENDIF
  IF ( KDILAT*KDILON.NE.NGRIDDES(IGRIDNB,2)*NGRIDDES(IGRIDNB,3) ) THEN
    WRITE(*,*) 'RGB_WDHDAT: YOUR GRID DIMENSIONS KDILON,KDILAT = ',&
     &          KDILON,KDILAT
    WRITE(*,*) '            DO NOT FIT WITH DEFINITION IN namelist_rgb :',&
     &          NGRIDDES(IGRIDNB,3), NGRIDDES(IGRIDNB,2)
    WRITE(*,*) '            -------------------------'
    WRITE(*,*) 'RGB_WDHDAT:  NO DATA IS RETURNED !!!'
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
    WRITE(*,*) 'RGB_WDHDAT: YOUR GRID DEFINITION IS ERRONEOUS !!'
    WRITE(*,*) '            grid number = ',IGRIDNB
    WRITE(*,*) ''
    WRITE(*,*) '            ---------------------'
    WRITE(*,*) 'RGB_WDHDAT:  NO DATA IS RETURNED  '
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

LLPRESENT=.FALSE.
DO ILOOP = 1,NBMODE
  IF ( TRIM(CDMODL).EQ.TRIM(CCNMODE(ILOOP)) ) THEN
    LLPRESENT=.TRUE.
    IMODENB=ILOOP
    EXIT
  ENDIF
ENDDO
IF (.NOT.LLPRESENT) THEN
  WRITE(*,*) 'RGB_WDHDAT: YOUR MODEL ',CDMODL,' IS NOT REFERENCED'
  WRITE(*,*) ''
  WRITE(*,*) '            ---------------------'
  WRITE(*,*) 'RGB_WDHDAT:  NO DATA IS RETURNED  '
  WRITE(*,*) '            ---------------------'
  IF ( LLSTOP ) STOP 99
  KREPON = -1
  KCODCH = -1
  RETURN
ENDIF
LLANALYSE=.FALSE.
IF (CCNMODE(IMODENB)(1:1).EQ.'A') LLANALYSE=.TRUE.

LLPRESENT=.FALSE.
DO ILOOP = 1,NBPARA
  IF ( TRIM(CDPARM).EQ.TRIM(CCNPARA(ILOOP)) ) THEN
    LLPRESENT=.TRUE.
    IPARANB=ILOOP
    EXIT
  ENDIF
ENDDO
IF (.NOT.LLPRESENT) THEN
  WRITE(*,*) 'RGB_WDHDAT:  PARAMETER ',CDPARM,' IS NOT REFERENCED'
  WRITE(*,*) ''
  WRITE(*,*) '            ---------------------'
  WRITE(*,*) 'RGB_WDHDAT:  NO DATA IS RETURNED' 
  WRITE(*,*) '            ---------------------'
  IF ( LLSTOP ) STOP 99
  KREPON = -1
  KCODCH = -1
  RETURN
ENDIF

LLPRESENT=.FALSE.
DO ILOOP = 1,NBLEVE
  IF ( TRIM(CDTNIV).EQ.TRIM(CCNLEVE(ILOOP)) ) THEN
    LLPRESENT=.TRUE.
    ILEVENB=ILOOP
    EXIT
  ENDIF
ENDDO
IF (.NOT.LLPRESENT) THEN
  WRITE(*,*) 'RGB_WDHDAT:  LEVEL TYPE ',CDTNIV,' IS NOT REFERENCED'
  WRITE(*,*) ''
  WRITE(*,*) '            ---------------------'
  WRITE(*,*) 'RGB_WDHDAT:  NO DATA IS RETURNED'
  WRITE(*,*) '            ---------------------'
  IF ( LLSTOP ) STOP 99
  KREPON = -1
  KCODCH = -1
  RETURN
ENDIF

IDUREE = NINT( PECHEA / 1000.)
!
! We have the possibility to asked a non cumulated value for the parameter
! by adding a duration in PECHEA: PECHEA = IECHEA + 1000*IDUREE
! If IDUREE .ne. 0 then the asked value is cumulated between IECHEA-IDUREE
! and IECHEA instead of between 0 and IECHEA.
!
LLPRESENT=.FALSE.
IF (IDUREE.GE.1) THEN
! In this case, the time range indicator ISEC1(18) must be special!
  IF (NPARATIM(IPARANB).GT.1 .AND. NPARATIM(IPARANB).LT.120) THEN
    IECHEA2 = NINT( PECHEA ) - IDUREE*1000
    IECHEA1 = IECHEA2 - IDUREE
    LLPRESENT=.TRUE.
    IF (IECHEA1.LT.0) LLPRESENT=.FALSE.
  ENDIF
ELSE
  IECHEA2 = NINT( PECHEA )
  IECHEA1 = 0
  LLPRESENT=.TRUE.
ENDIF
IF (.NOT.LLPRESENT) THEN
  WRITE(*,*) 'RGB_WDHDAT:  INCOHERENCY BETWEEN PECHEA = ',PECHEA
  WRITE(*,*) '             AND NPARATIM(',IPARANB,') = ',NPARATIM(IPARANB)
  IF (IDUREE.NE.0) WRITE(*,*) '             (IDUREE=',IDUREE,')'
  WRITE(*,*) ''
  WRITE(*,*) '            ---------------------'
  WRITE(*,*) 'RGB_WDHDAT:  NO DATA IS RETURNED'
  WRITE(*,*) '            ---------------------'
  IF ( LLSTOP ) STOP 99
  KREPON = -1
  KCODCH = -1
  RETURN
ENDIF

!
! Final initializations
!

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

! Initialization of the list of field characteristics ILIST
!
ILIST = -1           ! -1 is the wild card (all value is accepted)
 
! level
SELECT CASE (NLEVEDES(ILEVENB))        ! Type of level indicator ISEC1(7)
CASE (101, 104, 106, 108, 110, 112, 114, 116)
! Layer type level => KNIVAU contains 2 values INIVAU1 the top
! and INIVAU2 the bottom ( KNIVAU = INIVAU1*1000 + INIVAU2 )
  INIVAU1 = KNIVAU/1000
  INIVAU2 = KNIVAU - 1000*INIVAU1
CASE DEFAULT
  ILIST(2) = KNIVAU
  INIVAU1 = -1
  INIVAU2 = -1
END SELECT
! Timestep for a simple forecast or an (initialized or not) analysis
IF ( NPARATIM(IPARANB).EQ.0 .OR. NPARATIM(IPARANB).EQ.1 ) THEN
  ILIST(5) = IECHEA2
! Timestep for a product with valid time ranging between ref time + IECHEA1 
!                                                    and ref time + IECHEA2
ELSEIF (NPARATIM(IPARANB).EQ.2) THEN
  ILIST(5) = IECHEA2*10000 + IECHEA1
ENDIF
! data representation type:
ILIST(9) = NGRIDDES(IGRIDNB,1)
! level type
ILIST(10)= NLEVEDES(ILEVENB)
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
! gaussian grids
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

! Initialization of the list of dates included between ITADDE and ITADFI
! If one element of ILISTDAT is equal to -1, there is an error

CALL RGB_DATES(ITADDE, ITADFI, ITADPA, ILISTDAT, KDIDAT)

IF (ILISTDAT(1,1).EQ.-1) THEN
  WRITE(*,*) ''
  WRITE(*,*) 'RGB_WDHDAT: DATES INCOHERENCY !!'
  WRITE(*,*) ''
  WRITE(*,*) '            ---------------------'
  WRITE(*,*) 'RGB_WDHDAT:  NO DATA IS RETURNED' 
  WRITE(*,*) '            ---------------------'
  IF ( LLSTOP ) STOP 99
  KREPON = -1
  KCODCH = -1
  RETURN
ENDIF

#ifdef DEBUG
print *
print *,'IGRIDNB, IMODENB, IPARANB, ILEVENB = ',&
&        IGRIDNB, IMODENB, IPARANB, ILEVENB
print *
print *,' ILIST(1:10) = ',ILIST(1:10)
print *,' ILIST(11:20) = ',ILIST(11:20)
print *
print *,'Recherche des dates comprises entre ',ITADDE,' et ',ITADFI
print *
#endif
!
!
! 3/  LOOP ON AVAILABLE GRIB FILES, suitable couples (tab,param)
!      asked dates and GRIB products on a file, to initialize PCHAMP
!
!

!
! 3-1/ LOOP ON AVAILABLE GRIB FILES
!

!
DO IFILE = 1,NBFICH
  CLINFILE = CCNFICH(IFILE)

#ifdef DEBUG
  print *,'Fichier : ',CLINFILE
  print *
#endif


!
! 3-2/ LOOP on valid dates
!
  DO IDATE = 1,KDIDAT

    IF (KCODCH(IDATE).EQ.0) CYCLE              ! date already found

! date : YYYYMMDD
    ILIST(3) = ILISTDAT(IDATE,1)*10000 + ILISTDAT(IDATE,2)*100 +   &
             & ILISTDAT(IDATE,3)
! time : HHMM
    ILIST(4) = ILISTDAT(IDATE,4) * 100 + ILISTDAT(IDATE,5)
#ifdef DEBUG
    print *,'test of date num ',IDATE,' : ',ILISTDAT(IDATE,:)
#endif

!
! 3-3/ LOOP on suitable couples (table nb,parameter nb)
!
    DO ITABPAR = 1,JPXNTABPAR

! Is there still some valid parameter descriptors?
      IF ( NPARADES(IPARANB,1,ITABPAR).EQ.-1 .OR. &
         & NPARADES(IPARANB,2,ITABPAR).EQ.-1 ) CYCLE
    
! tttppp, where ttt=table number, and ppp=parameter number in the table
      ILIST(1) = NPARADES(IPARANB,1,ITABPAR)*1000 + &
               & NPARADES(IPARANB,2,ITABPAR)

#ifdef DEBUG
      print *,'test of couple (tab,par) number : ',ITABPAR,&
      &       ', ILIST(1) : ',ILIST(1)
#endif
!
! 3-4/ Infinite LOOP on GRIB products of the file
!
      IN = 0   ! Index for the GRIB products in the file CLINFILE
      DO
        INEXT = PBGBFIND(CLINFILE, ILIST, IN)  ! Position of the next suitable
!                                           GRIB product in the file CLINFILE.
        IF ( INEXT.LT.0 ) THEN
#ifdef DEBUG
          WRITE (*,*)
          WRITE (*,*) 'RGB_WDHDAT: EOF on ',CLINFILE
          WRITE (*,*)
#endif
          EXIT
        ENDIF
!
! Allocate buffer to stock GRIB field
!
        ISIZE = PBGLENG(CLINFILE,INEXT)  ! size in byte of the GRIB product
        IF (ISIZE.EQ.-1) THEN
          WRITE (*,*) 'RGB_WDHDAT: PROBLEM WITH PBGLENG, FIELD NUMBER :',&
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
          WRITE (*,*) 'RGB_WDHDAT: PROBLEM WITH PBGGET IN READING FIELD'
          WRITE (*,*) '            FOR PARAMETER = ',CDPARM
          WRITE (*,*) '            CLINFILE, ILENBYTES, INEXT = ',&
          &                        CLINFILE, ILENBYTES, INEXT
          IF (LLSTOP) STOP 99
          IN = INEXT
          CYCLE
        ENDIF
!
! Decoding INBUFF to get information on the field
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
          WRITE (*,*) 'RGB_WDHDAT: Information: GRIBEX has decoded data with a mask'
          WRITE (*,*) '            Missing data points have the value ',XMASK
          WRITE (*,*) '            for parameter = ',CDPARM,' on file ',CLINFILE
          WRITE (*,*) '----------'
          WRITE (*,*) ''
        ELSEIF (IRET.LT.0) THEN
          WRITE (*,*) ''
          WRITE (*,*) '----------'
          WRITE (*,*) 'RGB_WDHDAT: Warning, GRIBEX has met problem num ',IRET
          WRITE (*,*) '            for parameter = ',CDPARM,' on file ',CLINFILE
          WRITE (*,*) '            The corresponding data are not used'
          WRITE (*,*) '----------'
          WRITE (*,*) ''
          IN = INEXT
          CYCLE
        ELSEIF (IRET.GT.0) THEN
          WRITE (*,*) ''
          WRITE (*,*) '----------'
          WRITE (*,*) 'RGB_WDHDAT:   ERROR  num ',IRET,' during GRIBEX decoding'
          WRITE (*,*) '            for parameter = ',CDPARM,' on file ',CLINFILE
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
          WRITE (*,*) 'RGB_WDHDAT: WARNING, GRIBEX read a message containing no data'
          WRITE (*,*) '            for parameter = ',CDPARM,' on file ',CLINFILE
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
        CALL RGB_MODCTRL(ITEMP, IMODENB, ISEC1(2),ISEC1(3),ISEC1(22))
        IF (ITEMP.EQ.-9)  THEN
          IF (LLSTOP) STOP 99
          IN = INEXT
          CYCLE
        ELSEIF (ITEMP.EQ.-1)  THEN
#ifdef DEBUG
          print *,'Modele ',CCNMODE(IMODENB),IMODENB, &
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
        IF (NPARATIM(IPARANB).GE.3 .AND. NPARATIM(IPARANB).LE.119) THEN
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
            IF ( (ISEC1(18).EQ.1 .AND. LLANALYSE ) .OR. &
               & (ISEC1(18).EQ.0 .AND. .NOT.LLANALYSE ) ) THEN
#ifdef DEBUG
              print *,'ISEC1(18) = ',ISEC1(18),' and LLANALYSE = ',&
              &       LLANALYSE,'. So, this field is not kept'
#endif
              IN = INEXT
              CYCLE
            ENDIF
          ENDIF
!
! Control of the level in case of layer type (the other type is already controled)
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
! This field is considered as CORRECT !
!
        ICOMPTEUR = ICOMPTEUR + 1
        KCODCH(IDATE) = 0
#ifdef DEBUG
        print *,'Date num ',ICOMPTEUR,' is found :',ILISTDAT(IDATE,:)
#endif
! Copy decoded data ZSEC4 into PCHAMP

        PCHAMP(1:KDILON,1:KDILAT,IDATE) = ZSEC4(1:KDILON,1:KDILAT)
        EXIT
!
! End of the infinite loop on GRIB products of the file
!
      ENDDO
      IF (ICOMPTEUR.EQ.KDIDAT .OR. KCODCH(IDATE).EQ.0) EXIT
!
! End of loop on suitable couple (param nb, table,nb)  (ITABPAR = 1,JPXNTABPAR)
!
    ENDDO
    IF (ICOMPTEUR .EQ. KDIDAT) EXIT
!
! End of loop on valid dates  (IDATE = 1,KDIDAT)
!
  ENDDO
  IF (ICOMPTEUR .EQ. KDIDAT) EXIT
!
! End of loop on available files containing GRIB       (IFILE = 1,NBFICH)
!
ENDDO

 
#ifdef DEBUG
print *
print *,'Dates that have been found :'
print *
do idate = 1, kdidat
  if (kcodch(idate).EQ.0) then
    print *,ILISTDAT(idate,:)
    print *, '  valeurs (1,1) (1,5) du champ : ', &
    &             PCHAMP(1,1,idate), PCHAMP(1,5,idate)
  endif
enddo
print *
#endif

KREPON = ICOMPTEUR
RETURN
END
