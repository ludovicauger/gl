SUBROUTINE WDUGLN(KREPON, CDGRIL, KOPZON, KCORSG, CDMODL, CDPARM, CDTNIV,&
                & KNIDEB, KNIFIN, KLINIV, KDIMLI, KNOMBR)

USE RGB_MODULE

IMPLICIT NONE

!**** *WDUGLN*  - RETURNS THE NUMBER AND THE LIST OF LEVELS AVAILABLE
!                 FOR A TYPE OF GRIB PRODUCT ON FILE(S) AND
!                 INCLUDED IN THE RANGE "KNIDEB" AND "KNIFIN".
!                 ALL DATES AND TIMES ARE MIXED TO GIVE ONE PROFIL.
!

!        EXPLICIT ARGUMENTS
!        --------------------

INTEGER (KIND=JPIM) :: KREPON         ! input/output: if KREPON=0 in input,
                                      !  any encountered error will stop the prg
                                      !  if not, an error code will be generated
                                      !  in KREPON in case of error (-1).
                                      !  If no error, KREPON=KNOMBR in output.
CHARACTER(LEN=JPMAXLGRINA) :: CDGRIL  ! input: symbolic name of the grid
INTEGER (KIND=JPIM) :: KOPZON         ! input: grid option (entire/sub-grid)
INTEGER (KIND=JPIM) :: KCORSG(6)      ! input: array describing the possible
                                      !        subgrid
CHARACTER(LEN=JPMAXLMODNA) :: CDMODL  ! input: symbolic name of the model
CHARACTER(LEN=JPMAXLPARNA) :: CDPARM  ! input: symbolic name of the parameter
CHARACTER(LEN=JPMAXLLEVNA) :: CDTNIV  ! input: symbolic name of the level
INTEGER (KIND=JPIM) :: KNIDEB         ! input: value of the first asked level
INTEGER (KIND=JPIM) :: KNIFIN         ! input: value of the last asked level
INTEGER (KIND=JPIM) :: KLINIV(KDIMLI) ! output: array containing the KNOMBR
                                      !         level values
INTEGER (KIND=JPIM) :: KDIMLI         ! input: KLINIV dimension
INTEGER (KIND=JPIM) :: KNOMBR         ! output: levels number

!     EXTERNALS.
!     ----------

INTEGER  PBGGET, PBGLENG, PBGBFIND, PBGLEVL
EXTERNAL PBGGET, PBGLENG, PBGBFIND, PBGLEVL

EXTERNAL RGB_INIT, RGB_GRID, GRIBEX, RGB_MODCTRL
EXTERNAL RGB_GRIDCTRL1, RGB_GRIDCTRL2, RGB_SORT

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
INTEGER ITEMP, ILOOP, ITABPAR
INTEGER, ALLOCATABLE :: INDEX(:)
INTEGER (KIND=JPIM) :: ISELEC(KDIMLI)
INTEGER IFILE, ILEVEL, ILEVMIN, ILEVMAX
INTEGER IGRIDNB, IMODENB, IPARANB, ILEVENB
INTEGER ILAT1, ILAT2, ILON1, ILON2, IDILAT, IDILON
LOGICAL LLPRESENT, LLSTOP, LLAYER
CHARACTER*128 CLINFILE


!
!
!  1/  INITIALIZATIONS
!
!
! configuration of the RGB software:

#ifdef DEBUG
WRITE(*,*) '----------------'
WRITE(*,*) 'RGB_WDUGLN: CALL'
WRITE(*,*) '----------------'
#endif

KLINIV = 0
KNOMBR = 0

LLSTOP = .FALSE.
IF ( KREPON.EQ.0 ) LLSTOP=.TRUE.  ! Stop as soon as an error is encountered

CALL RGB_INIT(IRET)
IF (IRET.LT.0) THEN
  WRITE(*,*) 'RGB_WDUGLN: PROBLEM WITH INITIALISATION PHASE !!!'
  WRITE(*,*) ''
  WRITE(*,*) '            -------------------------'
  WRITE(*,*) 'RGB_WDUGLN:  NO DATA IS RETURNED !!!'
  WRITE(*,*) '            -------------------------'
  IF ( LLSTOP ) STOP 99
  KREPON = -1
  RETURN
ENDIF

!
! To only decode section 0, 1 and 2 of GRIB
! (CLOPER='J' had been better to decode also integer section 4
!  but it seems that ISEC4(1) (total nb of values) is wrong for
!  spectral fields -> we have to compute it).
!
CLOPER = 'I'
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
print *,'KNIDEB = ',KNIDEB
print *,'KNIFIN = ',KNIFIN
#endif

IF (KOPZON.LT.0 .OR. KOPZON.GT.2) THEN
  WRITE(*,*) 'RGB_WDUGLN: YOUR ARGUMENT KOPZON = ',KOPZON,' IS NOT REFERENCED'
  WRITE(*,*) ''
  WRITE(*,*) '            -------------------------'
  WRITE(*,*) 'RGB_WDUGLN:  NO DATA IS RETURNED !!!'
  WRITE(*,*) '            -------------------------'
  IF ( LLSTOP ) STOP 99
  KREPON = -1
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
  WRITE(*,*) 'RGB_WDUGLN: YOUR GRID ',TRIM(CDGRIL),' IS NOT REFERENCED'
  WRITE(*,*) ''
  WRITE(*,*) '            -------------------------'
  WRITE(*,*) 'RGB_WDUGLN:  NO DATA IS RETURNED !!!'
  WRITE(*,*) '            -------------------------'
  IF ( LLSTOP ) STOP 99
  KREPON = -1
  RETURN
ENDIF
SELECT CASE (NGRIDDES(IGRIDNB,1))
!
! lat-lon grids
CASE (0, 10, 20, 30)
  IF (KOPZON.EQ.0) THEN
    IDILAT = NGRIDDES(IGRIDNB,2)
    IDILON = NGRIDDES(IGRIDNB,3)
  ELSE
    IF ( KCORSG(5).LE.0 .OR. KCORSG(6).LE.0 ) THEN
      WRITE(*,*) ''
      WRITE(*,*) 'RGB_WDUGLN: YOUR SUB-GRID DEFINITION IS INCORRECT:'
      WRITE(*,*) 'INCREMENTS KCORSG(5) or KCORSG(6) = ',KCORSG(5),     &
      &          KCORSG(6),' CAN NOT BE NEGATIVE OR NULL !'
      WRITE(*,*) ''
      WRITE(*,*) '            -------------------------'
      WRITE(*,*) 'RGB_WDUGLN:  NO DATA IS RETURNED !!!'
      WRITE(*,*) '            -------------------------'
      IF ( LLSTOP ) STOP 99
      KREPON = -1
      RETURN
    ENDIF
    IDILON = 1 + (KCORSG(4)-KCORSG(3))/KCORSG(6)
    IDILAT = 1 + (KCORSG(2)-KCORSG(1))/KCORSG(5)
    IF ( (IDILON-1)*KCORSG(6) .NE. KCORSG(4)-KCORSG(3) .OR. &
         (IDILAT-1)*KCORSG(5) .NE. KCORSG(2)-KCORSG(1)       ) THEN
      WRITE(*,*) 'RGB_WDUGLN: THE COMPUTED LATITUDES NUMBER = ',IDILAT
      WRITE(*,*) '            OR THE COMPUTED LONGITUDES NUMBER = ',IDILON
      WRITE(*,*) '            IS/ARE NOT A ROUND NUMBER WITH KCORSG = ',&
      &          KCORSG
      WRITE(*,*) ''
      WRITE(*,*) '            -------------------------'
      WRITE(*,*) 'RGB_WDUGLN:  NO DATA IS RETURNED !!!'
      WRITE(*,*) '            -------------------------'
      IF ( LLSTOP ) STOP 99
      KREPON = -1
      RETURN
    ENDIF
    IF (IDILON.LE.0 .OR. IDILON.GT.JPXLON) THEN
      WRITE(*,*) 'RGB_WDUGLN: THE COMPUTED LONGITUDES NUMBER = ',IDILON,&
      &          ' IS OUT OF RANGE'
      WRITE(*,*) '            THE RANGE IS GIVEN IN MODULE RGB_MODULE: 1->',JPXLON
      WRITE(*,*) ''
      WRITE(*,*) '            -------------------------'
      WRITE(*,*) 'RGB_WDUGLN:  NO DATA IS RETURNED !!!'
      WRITE(*,*) '            -------------------------'
      IF ( LLSTOP ) STOP 99
      KREPON = -1
      RETURN
    ENDIF
    IF (IDILAT.LE.0 .OR. IDILAT.GT.JPXLAT) THEN
      WRITE(*,*) 'RGB_WDUGLN: THE COMPUTED LATITUDES NUMBER = ',IDILAT,&
      &          ' IS OUT OF RANGE'
      WRITE(*,*) '            THE RANGE IS GIVEN IN MODULE RGB_MODULE: 1->',JPXLAT
      WRITE(*,*) ''
      WRITE(*,*) '            -------------------------'
      WRITE(*,*) 'RGB_WDUGLN:  NO DATA IS RETURNED !!!'
      WRITE(*,*) '            -------------------------'
      IF ( LLSTOP ) STOP 99
      KREPON = -1
      RETURN
    ENDIF
  ENDIF
!
! all grids but lat-lon grids
!
CASE DEFAULT
!
! for these kinds of grids, KOPZON must be equal to 0
  IF (KOPZON.NE.0 ) THEN
    WRITE(*,*) 'RGB_WDUGLN: ERROR!! For the grid ',TRIM(CDGRIL),' which is not lat-lon'
    WRITE(*,*) '            you can not asked a sub-grid or a sub-area (KOPZON=',KOPZON,')'
    WRITE(*,*) '            KOPZON must be equal to 0'
    WRITE(*,*) ''
    WRITE(*,*) '            -------------------------'
    WRITE(*,*) 'RGB_WDUGLN:  NO DATA IS RETURNED !!!'
    WRITE(*,*) '            -------------------------'
    IF ( LLSTOP ) STOP 99
    KREPON = -1
    RETURN
  ENDIF
  IF (NGRIDDES(IGRIDNB,1).EQ.90) THEN
! space view case, IDILAT= nb of pts along Y
!                  IDILON= nb of pts along X
    IDILAT = NGRIDDES(IGRIDNB,3)
    IDILON = NGRIDDES(IGRIDNB,2)
  ELSE
    IDILAT = NGRIDDES(IGRIDNB,2)
    IDILON = NGRIDDES(IGRIDNB,3)
  ENDIF
END SELECT
!
! Initialization of ILAT1, ILAT2, ILON1, ILON2
!
SELECT CASE (NGRIDDES(IGRIDNB,1))
!
! lat-lon or gaussian grids
CASE (0, 10, 20, 30, 4, 14, 24, 34)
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
    WRITE(*,*) 'RGB_WDUGLN: YOUR GRID DEFINITION IS ERRONEOUS !!'
    WRITE(*,*) '            grid number = ',IGRIDNB
    WRITE(*,*) ''
    WRITE(*,*) '            ---------------------'
    WRITE(*,*) 'RGB_WDUGLN:  NO DATA IS RETURNED  '
    WRITE(*,*) '            ---------------------'
    IF ( LLSTOP ) STOP 99
    KREPON = -1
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
  WRITE(*,*) 'RGB_WDUGLN: YOUR MODEL ',CDMODL,' IS NOT REFERENCED'
  WRITE(*,*) ''
  WRITE(*,*) '            ---------------------'
  WRITE(*,*) 'RGB_WDUGLN:  NO DATA IS RETURNED  '
  WRITE(*,*) '            ---------------------'
  IF ( LLSTOP ) STOP 99
  KREPON = -1
  RETURN
ENDIF

LLPRESENT=.FALSE.
DO ILOOP = 1,NBPARA
  IF ( TRIM(CDPARM).EQ.TRIM(CCNPARA(ILOOP)) ) THEN
    LLPRESENT=.TRUE.
    IPARANB=ILOOP
    EXIT
  ENDIF
ENDDO
IF (.NOT.LLPRESENT) THEN
  WRITE(*,*) 'RGB_WDUGLN:  PARAMETER ',CDPARM,' IS NOT REFERENCED'
  WRITE(*,*) ''
  WRITE(*,*) '            ---------------------'
  WRITE(*,*) 'RGB_WDUGLN:  NO DATA IS RETURNED' 
  WRITE(*,*) '            ---------------------'
  IF ( LLSTOP ) STOP 99
  KREPON = -1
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
  WRITE(*,*) 'RGB_WDUGLN:  LEVEL TYPE ',CDTNIV,' IS NOT REFERENCED'
  WRITE(*,*) ''
  WRITE(*,*) '            ---------------------'
  WRITE(*,*) 'RGB_WDUGLN:  NO DATA IS RETURNED'
  WRITE(*,*) '            ---------------------'
  IF ( LLSTOP ) STOP 99
  KREPON = -1
  RETURN
ENDIF

SELECT CASE (NGRIDDES(IGRIDNB,1))
!
! spectral field
CASE (50, 60, 70, 80)
  ALLOCATE(ZSEC4(1,JPXLAT))
  ILENP = JPXLAT
!
! all fields but spectral ones
CASE DEFAULT
  ALLOCATE(ZSEC4(IDILON,IDILAT))
  ILENP = IDILON * IDILAT
END SELECT

! Initialization of the list of field characteristics ILIST
!
ILIST = -1           ! -1 is the wild card (all value is accepted)
 
! data representation type:
ILIST(9) = NGRIDDES(IGRIDNB,1)
! level type
ILIST(10)= NLEVEDES(ILEVENB)

! grid selection
SELECT CASE (NGRIDDES(IGRIDNB,1))
!
! lat-lon grid
CASE (0, 10, 20, 30)
! Number of points along a parallel Ni
  ILIST(13)= IDILON
! Number of points along a meridian Nj
  ILIST(14)= IDILAT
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
    ILIST(13)= IDILON
! Number of points along a meridian Nj
    ILIST(14)= IDILAT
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
  ILIST(13)= IDILON
! Number of points along a meridian Nj
  ILIST(14)= IDILAT
END SELECT

! level description (the layer case is considered)

! Min and max of the asked levels

IF (KNIDEB.GE.KNIFIN) THEN
  ILEVMIN=KNIFIN
  ILEVMAX=KNIDEB
ELSE
  ILEVMIN=KNIDEB
  ILEVMAX=KNIFIN
ENDIF

SELECT CASE (NLEVEDES(ILEVENB))        ! Type of level indicator ISEC1(7)
CASE (101, 104, 106, 108, 110, 112, 114, 116)
! Layer type level => ILEV contains 2 values ILEV1 the top
! and ILEV2 the bottom of the layer ( ILEV = ILEV1*1000 + ILEV2 )
  LLAYER = .TRUE.
CASE DEFAULT
  LLAYER = .FALSE.
END SELECT

#ifdef DEBUG
print *
print *,'IGRIDNB, IMODENB, IPARANB, ILEVENB = ',&
&        IGRIDNB, IMODENB, IPARANB, ILEVENB
print *
print *,' ILIST(1:10) = ',ILIST(1:10)
print *,' ILIST(11:20) = ',ILIST(11:20)
print *
print *,'Recherche des niveaux compris entre ',ILEVMIN,' et ',ILEVMAX
print *
#endif
!
!
! 3/  LOOP ON AVAILABLE GRIB FILES, suitable couples (tab,param)
!             and GRIB products on a file, to initialize ISELEC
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
! 3-2/ LOOP on suitable couples (table nb,parameter nb)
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
    &       ',ILIST(1) : ',ILIST(1)
#endif

!
! 3-3/ Infinite LOOP on GRIB products of the file
!
    IN = 0   ! Index for the GRIB products in the file CLINFILE
    DO
      INEXT = PBGBFIND(CLINFILE, ILIST, IN)  ! Position of the next suitable
!                                           GRIB product in the file CLINFILE.
      IF ( INEXT.LT.0 ) THEN
#ifdef DEBUG
        WRITE (*,*)
        WRITE (*,*) 'RGB_WDUGLN: EOF on ',CLINFILE
        WRITE (*,*)
#endif
        EXIT
      ENDIF
! If level type is not a layer, we can know the value of this level
! without decoding GRIB, and verify if this product can be suitable:
! ilevmin<ilev<ilevmax.
! Model and grid remain to be controlled!
      IF (.NOT.LLAYER) THEN
        ILEVEL = PBGLEVL(CLINFILE, INEXT)
        IF ( ILEVEL.EQ.-1 ) THEN
          WRITE (*,*) 'RGB_WDUGSI: PROBLEM WITH PBGLEVL, PRODUCT NUMBER :',&
          &            INEXT
          WRITE (*,*) '            IN THE FILE : ',CLINFILE
          WRITE (*,*) ''
          IF (LLSTOP) STOP 99
          IN = INEXT
          CYCLE
        ENDIF

        IF ( ILEVEL.LT.ILEVMIN .OR. ILEVEL.GT.ILEVMAX ) THEN
          IN = INEXT
          CYCLE
        ENDIF
      ENDIF
!
! Allocate buffer to stock GRIB field
!
      ISIZE = PBGLENG(CLINFILE,INEXT)  ! size in byte of the GRIB product
      IF (ISIZE.EQ.-1) THEN
        WRITE (*,*) 'RGB_WDUGLN: PROBLEM WITH PBGLENG, FIELD NUMBER :',&
        &            INEXT
        WRITE (*,*) 'RGB_WDUGLN: IS LESS THAN 1 OR GREATER THAN THE NUMBER'
        WRITE (*,*) 'RGB_WDUGLN: OF PRODUCTS IN THE FILE : ',CLINFILE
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
        WRITE (*,*) 'RGB_WDUGLN: PROBLEM WITH PBGGET IN READING FIELD'
        WRITE (*,*) 'RGB_WDUGLN: FOR PARAMETER = ',CDPARM
        WRITE (*,*) 'RGB_WDUGLN: CLINFILE, ILENBYTES, INEXT = ',&
        &                        CLINFILE, ILENBYTES, INEXT
        IF (LLSTOP) STOP 99
        IN = INEXT
        CYCLE
      ENDIF
!
! Decoding documentation sections to get information on the field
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
        WRITE (*,*) 'RGB_WDUGLN: Information: GRIBEX has decoded data with a mask'
        WRITE (*,*) '            missing data points have the value ',XMASK
        WRITE (*,*) '            for parameter = ',CDPARM,' on file ',CLINFILE
        WRITE (*,*) '----------'
        WRITE (*,*) ''
      ELSEIF (IRET.LT.0) THEN
        WRITE (*,*) ''
        WRITE (*,*) '----------'
        WRITE (*,*) 'RGB_WDUGLN: Warning, GRIBEX has met problem num ',IRET
        WRITE (*,*) '            for parameter = ',CDPARM,' on file ',CLINFILE
        WRITE (*,*) '            The corresponding data are not used'
        WRITE (*,*) '----------'
        WRITE (*,*) ''
        IN = INEXT
        CYCLE
      ELSEIF (IRET.GT.0) THEN
        WRITE (*,*) ''
        WRITE (*,*) '----------'
        WRITE (*,*) 'RGB_WDUGLN:   ERROR  num ',IRET,' during GRIBEX decoding'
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
      SELECT CASE (NGRIDDES(IGRIDNB,1))
!
! lat-lon or spaceview grids
      CASE (0, 10, 20, 30, 90)
        ITEMP=ISEC2(2)*ISEC2(3)
!
! gaussian grids
      CASE (4, 14, 24, 34)
!   regular case
        IF (ISEC2(17).EQ.0) THEN
          ITEMP=ISEC2(2)*ISEC2(3)
!   reduced case
        ELSE
          ITEMP = 0
          DO ILOOP=1,ISEC2(3)
            ITEMP=ITEMP+ISEC2(22+ILOOP)
          ENDDO
        ENDIF
!
! spectral coeffecients
      CASE (50, 60, 70, 80)
        ITEMP=(ISEC2(2)+1)*(ISEC2(2)+2)
      END SELECT

      IF (ITEMP.NE.IDILON*IDILAT) THEN
        IN = INEXT
        CYCLE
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
! Control of the level in case of layer type
! (the other type is already controlled)
!
      IF (LLAYER) THEN
        ILEVEL = 1000*ISEC1(8) + ISEC1(9)
        IF ( ILEVEL.LT.ILEVMIN .OR. ILEVEL.GT.ILEVMAX ) THEN
          IN = INEXT
          CYCLE
        ENDIF
#ifdef DEBUG
        print *,'top and bottom levels of the layer : ',ISEC1(8), ISEC1(9)
#endif
      ENDIF
!
! Decide to record the level, to continue, to return or to stop the prg
!
      LLPRESENT = .FALSE.
      DO ILOOP = 1,KNOMBR
        IF (ISELEC(ILOOP).EQ.ILEVEL) THEN
          LLPRESENT = .TRUE.    ! This level has already been recorded
          EXIT
        ENDIF
      ENDDO
      IF (KNOMBR.EQ.KDIMLI .AND. .NOT.LLPRESENT) THEN
        WRITE (*,*) ''
        WRITE (*,*) '------------------'
        WRITE (*,*) 'RGB_WDUGLN: Error, your max levels number ',KDIMLI,&
        &           ' is smaller than the computed levels number.'
        WRITE (*,*) '------------------'
        WRITE (*,*) ''
        WRITE (*,*) ' You should increase your argument KDIMLI'
        IF (LLSTOP) STOP 99
        KREPON = -1
        RETURN
      ENDIF
!
      IF (.NOT.LLPRESENT) THEN
!
! This field is considered as SUITABLE !
!
        KNOMBR = KNOMBR + 1
        ISELEC(KNOMBR) = ILEVEL
#ifdef DEBUG
        print *,'Accepted level number ',KNOMBR,' : ',ILEVEL
#endif
      ENDIF
      IN = INEXT
      CYCLE
!
! End of the infinite loop on GRIB products of the file
!
    ENDDO
!
! End of loop on suitable couple (param nb, table,nb)  (ITABPAR = 1,JPXNTABPAR)
!
  ENDDO
!
! End of loop on available files containing GRIB       (IFILE = 1,NBFICH)
!
ENDDO

!
! 4/  Sort level values in ISELEC
!
IF ( KNOMBR.EQ.0 ) THEN
#ifdef DEBUG
   WRITE (*,*) 'RGB_WDUGLN: ------------------'
   WRITE (*,*) 'RGB_WDUGLN: no suitable field has been found !!!'
   WRITE (*,*) 'RGB_WDUGLN: ------------------'
#endif
   KREPON=0
   RETURN
ENDIF

ALLOCATE (INDEX(KNOMBR))
IF (KNIDEB.EQ.ILEVMIN) THEN
  ITEMP = 1                     ! levels will be sorted increasingly
ELSE
  ITEMP = -1                    ! levels will be sorted decreasingly
ENDIF

CALL RGB_SORT(ISELEC,INDEX,KNOMBR,ITEMP)

DO ILOOP = 1,KNOMBR
  KLINIV(ILOOP) = ISELEC(INDEX(ILOOP))
ENDDO

#ifdef DEBUG
print *
print *,'Nombre de niveaux trouves: ',KNOMBR
print *
print *,'Accepted levels summary :'
print *,(ISELEC(ILOOP),ILOOP=1,KNOMBR)
print *
print *,'Accepted levels summary after sorting:'
print *,'between ',KNIDEB,' and ',KNIFIN
print *,(KLINIV(ILOOP),ILOOP=1,KNOMBR)
print *
#endif

KREPON = KNOMBR
RETURN
END
