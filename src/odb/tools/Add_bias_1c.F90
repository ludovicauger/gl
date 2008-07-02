  PROGRAM ADD_BIAS

  USE RAD_BIAS_1C_UTI

! Add together bias 'core' array files for input to calc_bias.

  IMPLICIT NONE

  INTEGER, PARAMETER :: JPNY=27
  INTEGER, PARAMETER :: JPNX=8
  INTEGER, PARAMETER :: JPCHAN=27
  INTEGER         :: nobs(JPCHAN)
  REAL(KIND=LONG) :: vmean_dep(JPCHAN), vmean_abs(JPCHAN)
  REAL(KIND=LONG) :: vstd_dep(JPCHAN), vstd_abs(JPCHAN)
  INTEGER         :: nobst(JPCHAN)
  REAL(KIND=LONG) :: vmean_dept(JPCHAN), vmean_abst(JPCHAN)
  REAL(KIND=LONG) :: vstd_dept(JPCHAN), vstd_abst(JPCHAN)

  INTEGER :: nband(6), nbandl(6,0:1), n_band_ch(3,6,JPNY,0:1)
  INTEGER :: nbandt(6), nbandlt(6,0:1), n_band_cht(3,6,JPNY,0:1)

  INTEGER         :: nobsy(JPNY)
  REAL(KIND=LONG) :: xbar(JPNY,JPNX), ybar(JPNY)
  REAL(KIND=LONG) :: xcov(JPNY,JPNX,JPNX), ycov(JPNY), xycov(JPNY,JPNX)

  INTEGER         :: nobsyt(JPNY)
  REAL(KIND=LONG) :: xbart(JPNY,JPNX), ybart(JPNY)
  REAL(KIND=LONG) :: xcovt(JPNY,JPNX,JPNX), ycovt(JPNY), xycovt(JPNY,JPNX)

! Start of Routine.
! -----------------

  OPEN(11,FORM='UNFORMATTED')       ! Scan mean core arrays for N cycles
  OPEN(12,FORM='UNFORMATTED')       ! Total scan core array

  OPEN(13,FORM='UNFORMATTED')       ! Updated totals (output)
  OPEN(8,FILE='addbias.out',FORM='FORMATTED' )       ! (output)
 write(8,*)' start add_bias add together core arrays  **************** '

write(8,*)'Read Data from running sum file'

  READ(12) nobst(:)
  READ(12) vmean_dept(:)
  READ(12) vstd_dept(:)
  READ(12) vmean_abst(:)
  READ(12) vstd_abst(:)

  READ(12) nbandlt(:,:)
  READ(12) nbandt(:)
  READ(12) n_band_cht(:,:,:,:)

  READ(12) ybart(:)
  READ(12) ycovt(:)
  READ(12) xbart(:,:)
  READ(12) xycovt(:,:)
  READ(12) xcovt(:,:,:)
  READ(12) nobsyt(:)
write(8,*)'no of obs ',nobsyt

write(8,*)'Read Data to from new file'

  READ(11) nobs(:)
  READ(11) vmean_dep(:)
  READ(11) vstd_dep(:)
  READ(11) vmean_abs(:)
  READ(11) vstd_abs(:)

  READ(11) nbandl(:,:)
  READ(11) nband(:)
  READ(11) n_band_ch(:,:,:,:)

  READ(11) ybar(:)
  READ(11) ycov(:)
  READ(11) xbar(:,:)
  READ(11) xycov(:,:)
  READ(11) xcov(:,:,:)
  READ(11) nobsy(:)

 write(8,*)'no of obs ',nobs
! Add arrays to form new set

  nobst(:)      = nobst(:)      + nobs(:)
  vmean_dept(:) = vmean_dept(:) + vmean_dep(:)
  vstd_dept(:)  = vstd_dept(:)  + vstd_dep(:)
  vmean_abst(:) = vmean_abst(:) + vmean_abs(:) 
  vstd_abst(:)  = vstd_abst(:)  + vstd_abs(:) 

  nbandlt(:,:)        = nbandlt(:,:)        + nbandl(:,:)
  nbandt(:)           = nbandt(:)           + nband(:)
  n_band_cht(:,:,:,:) = n_band_cht(:,:,:,:) + n_band_ch(:,:,:,:)

  ybart(:)     = ybart(:)     + ybar(:)
  ycovt(:)     = ycovt(:)     + ycov(:)
  xbart(:,:)   = xbart(:,:)   + xbar(:,:)
  xycovt(:,:)  = xycovt(:,:)  + xycov(:,:)
  xcovt(:,:,:) = xcovt(:,:,:) + xcov(:,:,:)
  nobsyt(:)    = nobsyt(:)    + nobsy(:)

write(8,*)' Write sum to new file'
write(8,*) ' no  of     nobst ',nobst

  WRITE(13) nobst(:)
  WRITE(13) vmean_dept(:)
  WRITE(13) vstd_dept(:)
  WRITE(13) vmean_abst(:)
  WRITE(13) vstd_abst(:)

  WRITE(13) nbandlt(:,:)
  WRITE(13) nbandt(:)
  WRITE(13) n_band_cht(:,:,:,:)

  WRITE(13) ybart(:)
  WRITE(13) ycovt(:)
  WRITE(13) xbart(:,:)
  WRITE(13) xycovt(:,:)
  WRITE(13) xcovt(:,:,:)
  WRITE(13) nobsyt(:)

write(8,*)' no  of     nobsyt ',nobsyt
! Output number of obs for script

! WRITE(6,*) MAXVAL(nobst(:))

! End of Routine.
! ---------------

  CLOSE(11)
  CLOSE(12)
  CLOSE(13)
write(8,* )' end of add_bias_1c ###############################'
  END PROGRAM ADD_BIAS
