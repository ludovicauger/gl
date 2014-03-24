PROGRAM eda_rad_coefs

! Program to calculate scaling fits from statistics of standard 
! deviations of FG-departures as a function of ensemble spread, of 
! the form: stdev(FG-depar) = a + b*es
! where es is the ensemble spread.
! 
! Usage:
!   eda_rad_coefs filename [col1 col2...]
!
! where filename is an ASCII-column file and col1 col2... (if provided)
! are column names which should be used to determine different scaling 
! coefficients.
!
! The program assumes that the following columns are provided in the
! input file:
! es - Ensemble spread for bin
! n - Number of observations per bin
! avg.fgdep avg_fgdep - Mean FG departure per bin
! rms.fgdep rms_fgdep - RMS of FG departure per bin
!
! All other columns are treated as "keys" to be able to calculate different
! fits for different distinct combinations of column values. If no column
! names are provided as arguments, all combinations of key values will have
! their own model (their own a & b). If some names are provided, then
! these columns will be used to get different models for b, whereas different
! values in other keys will get the same b (but different a). This allows,
! for instance, to calculate the same scaling factor for the same channel
! on different satellites (giving chan as column name argument).
!
!  Niels Bormann, July 2012
!==============================================================

USE eda_rad_aux

IMPLICIT none

INTEGER(KIND=jpim), PARAMETER :: nmin = 100
INTEGER(KIND=jpim), PARAMETER :: nmin_regress = 5

INTEGER(KIND=jpim)     :: nrows
INTEGER(KIND=jpim)     :: nsubkey
INTEGER(KIND=jpim)     :: idone, i, j
INTEGER(KIND=jpim)     :: ist, ien
INTEGER(KIND=jpim)     :: iitem
INTEGER(KIND=jpim)     :: ilkey, ifkey
INTEGER(KIND=jpim)     :: ies
INTEGER(KIND=jpim)     :: in
INTEGER(KIND=jpim)     :: imfgd
INTEGER(KIND=jpim)     :: irfgd
INTEGER(KIND=jpim)     :: isubkey
INTEGER(KIND=jpim)     :: iargc, narg, ncol

REAL(KIND=jprb), ALLOCATABLE, DIMENSION(:,:)  :: stats
REAL(KIND=jprb), ALLOCATABLE, DIMENSION(:,:)  :: subkey
REAL(KIND=jprb), ALLOCATABLE, DIMENSION(:)    :: sxy, sy, sx, sx2, a, n
REAL(KIND=jprb)   :: b, dum1, dum2

INTEGER(KIND=jpim), ALLOCATABLE, DIMENSION(:)  :: idx
INTEGER(KIND=jpim), ALLOCATABLE, DIMENSION(:)  :: ilut

LOGICAL, ALLOCATABLE, DIMENSION(:)  :: done
LOGICAL, ALLOCATABLE, DIMENSION(:)  :: mask
LOGICAL :: litem

CHARACTER(LEN=256)  :: filename
CHARACTER(LEN=256)  :: header
CHARACTER(LEN=len_col_name), DIMENSION(20) :: ccol
CHARACTER(LEN=len_col_name):: char1

TYPE(data_frame) :: statsdf

!==============================================

!----------------------------------------------
! Get arguments
!----------------------------------------------
narg=IARGC()
IF(narg < 1)THEN
  WRITE(*,*) 'Usage: eda_rad_coefs filename <column for key1> <column for key2> ...'
  STOP
ENDIF

CALL getarg(1,filename)
IF(narg > 1)THEN
  DO i = 2, narg
    CALL getarg(i,ccol(i-1))
  ENDDO
  ncol = narg-1
ELSE
  ncol = -1
ENDIF

!----------------------------------------------
! Read file and identify required columns
!----------------------------------------------

CALL read_data_frame(filename, statsdf)

ALLOCATE(ilut(statsdf%ncol))
ilut = -1
IF(ncol > 0)THEN
  ifkey = statsdf%ncol-3-ncol
  ilkey = statsdf%ncol-3-1
ELSE
  ifkey = 1
  ilkey = ifkey - 1
ENDIF
isubkey = 0
DO i = 1, statsdf%ncol
  char1=statsdf%col_names(i)
! SELECT CASE(TRIM(statsdf%col_names(i)))
!   CASE ('es')
    IF('es'==char1(1:2))then
      ilut(statsdf%ncol-3)=i 
      ies = statsdf%ncol-3
!   CASE ('n') 
    ELSEIF('n'==char1(1:1))then
      ilut(statsdf%ncol-2)=i 
      in = statsdf%ncol-2
!   CASE ('rms.fgdep','rms_fgdep') 
    ELSEIF('rms.fgdep'==char1(1:9).OR.'rms_fgdep'==char1(1:9))then
      ilut(statsdf%ncol)=i 
      irfgd = statsdf%ncol
!   CASE ('avg.fgdep','avg_fgdep') 
    ELSEIF('avg.fgdep'==char1(1:9).OR.'avg_fgdep'==char1(1:9))then
      ilut(statsdf%ncol-1)=i 
      imfgd = statsdf%ncol-1
!   CASE DEFAULT      ! Any other column...
    ELSE
      IF(ncol > 0)THEN        ! If columns have been specified as keys, then
        litem = .FALSE.       ! work out where they are...
        DO j = 1, ncol
          IF(TRIM(statsdf%col_names(i))==ccol(j))THEN
            ilut(ifkey+j-1) = i
            litem = .TRUE.
            EXIT
          ENDIF
        ENDDO
        IF(.NOT.litem)THEN           ! If it's not a selected column,
          isubkey = isubkey + 1      ! use it as a subkey column
          ilut(isubkey) = i               
        ENDIF
      ELSE                    ! If not, then just use whatever is there
        ilkey = ilkey + 1
        ilut(ilkey) = i
      ENDIF
! END SELECT
  ENDIF
ENDDO

IF(ANY(ilut < 1))THEN
  WRITE(*,*) 'eda_rad_coefs: Column look up table incorrect'
  WRITE(*,*) '  Are some required columns missing?'
  STOP
ENDIF

ALLOCATE(stats(statsdf%ncol,statsdf%nrow))
DO i = 1, statsdf%nrow
  stats(:,i) = statsdf%val(ilut,i)
END DO

! Convert RMS to stdev

stats(irfgd,:) = SQRT(stats(irfgd,:)**2 - stats(imfgd,:)**2)
nrows = statsdf%nrow

!----------------------------------------------
! Prepare regression calculations
!----------------------------------------------

! Allocate required arrays
ALLOCATE(mask(nrows))
ALLOCATE(done(nrows))
ALLOCATE(idx(nrows))
done = .FALSE.

! The following are heavily over-dimensioned for all normal purposes
IF(ifkey > 1)THEN
  ALLOCATE(subkey(ifkey-1,nrows))
ENDIF
Allocate(sxy(nrows))
Allocate(sx(nrows))
Allocate(sy(nrows))
Allocate(sx2(nrows))
Allocate(n(nrows))
Allocate(a(nrows))

! Process data
header=""
DO i = 1, ilkey
  header = TRIM(header)//" "//statsdf%col_names(ilut(i))
ENDDO
header = TRIM(header)//" n sigmao scale"
WRITE(*,'(A)') TRIM(header)

!----------------------------------------------
! Perform regressions for all keys/subkeys found
!----------------------------------------------
! In the following, subkeys are column-value combinations for which
! the same b-value is calculated, but different a values.
idone = 1
DO
  IF(ANY(.NOT.done))THEN

    ! Look for first key not done yet
    DO idone = idone, nrows
      IF(.NOT.done(idone)) EXIT
    ENDDO

    nsubkey = 0
    idx = -1
    ! Mask all items matching the key
    DO i = idone, nrows
      mask(i) = ALL(stats(ifkey:ilkey,i) == stats(ifkey:ilkey,idone))
      IF(mask(i))THEN
        ! If there are subkeys, build a list of subkeys and an index
        IF(ifkey > 1)THEN
          IF(nsubkey > 0)THEN
            DO j = 1, nsubkey
              IF(ALL(subkey(:,j) == stats(1:(ifkey-1),i)))THEN
                idx(i) = j
                EXIT
              ENDIF
            ENDDO
            IF(idx(i) < 0)THEN  
              nsubkey = nsubkey + 1
              subkey(:,nsubkey) = stats(1:(ifkey-1),i)
              idx(i) = nsubkey
            ENDIF
          ELSE
            subkey(:,1) = stats(1:(ifkey-1),i)
            nsubkey = 1
            idx(i) = 1
          ENDIF
        ENDIF
      ENDIF
    ENDDO
    IF(nsubkey == 0)THEN
      nsubkey = 1
      idx = 1
    ENDIF

    ! Initialise required variables
    sxy(1:nsubkey)=0.; sx(1:nsubkey)=0.; sy(1:nsubkey)=0.; sx2(1:nsubkey)=0.; 
    n(1:nsubkey)=0
    ! Perform weighted linear regression on masked items
    DO i = idone, nrows
      IF(mask(i) .AND. stats(in,i) > nmin )THEN
        n(idx(i))   = n(idx(i)) + stats(in,i)
        sx(idx(i))  = sx(idx(i)) + stats(in,i) * stats(ies,i)**2
        sy(idx(i))  = sy(idx(i)) + stats(in,i) * stats(irfgd,i)**2
        sxy(idx(i)) = sxy(idx(i)) &
                      + stats(in,i) * stats(ies,i)**2 * stats(irfgd,i)**2
        sx2(idx(i)) = sx2(idx(i)) + stats(in,i) * stats(ies,i)**4
      ELSE
        idx(i) = -1
      ENDIF
    ENDDO

    ! Now calculate regression parameters
    dum1 = 0.0; dum2 = 0.0
    DO j = 1, nsubkey
      IF(n(j) > 0)THEN
        dum1 = dum1 + sxy(j) - sx(j)*sy(j)/n(j)
        dum2 = dum2 + sx2(j) - sx(j)**2/n(j)
      ELSE
        dum1 = -999.
        dum2 = 999.
      ENDIF
    ENDDO
    b = dum1/dum2
    IF(b > 0.)THEN
      b = SQRT(b)
    ELSE
      b = 0.0       ! Fit for a becomes just the mean
    ENDIF
    DO j = 1, nsubkey
      IF(n(j) > 0 )THEN
        a(j) = (sy(j) - b**2 * sx(j))/n(j)
      ELSE
        a(j) = -1.0
      ENDIF
      IF(a(j)>0)THEN
        a(j) = SQRT(a(j))
      ELSE
        a(j) = -1.0
      ENDIF
    ENDDO

    ! Output if sensible
    DO j = 1, nsubkey
      IF(Count(idx == j) >= nmin_regress)THEN
        IF(ifkey > 1)THEN
          WRITE(*,'(100(f13.3,1x))') subkey(:,j),stats(ifkey:ilkey,idone),&
           &      n(j),a(j),b
        ELSE
          WRITE(*,'(100(f13.3,1x))') stats(ifkey:ilkey,idone),&
           &      n(j),a(j),b
        ENDIF
      ENDIF
    ENDDO

    ! Housekeeping
    done = done .OR. mask
    idone = idone + 1

    IF(idone > nrows) EXIT
  ELSE
    EXIT
  ENDIF
END DO

DEALLOCATE(mask)
DEALLOCATE(done)
DEALLOCATE(idx)
DEAllocate(sxy)
DEAllocate(sx)
DEAllocate(sy)
DEAllocate(sx2)
DEAllocate(n)
DEAllocate(a)
DEALLOCATE(stats)
IF(ALLOCATED(subkey))THEN
  DEALLOCATE(subkey)
ENDIF

END PROGRAM eda_rad_coefs
