  PROGRAM ADD_SCAN

! To add together two scan 'core' files.

  USE RAD_BIAS_1C_UTI

  IMPLICIT NONE

  INTEGER, PARAMETER :: JPNY=27
  INTEGER, PARAMETER :: JPCHAN=27
  INTEGER, PARAMETER :: JPSCAN=90
  
  INTEGER, PARAMETER :: JBAND=18
  INTEGER, PARAMETER :: BOFF = JBAND/2 + 1
  REAL,    PARAMETER :: BDIV = 180.0/JBAND + 0.0001

  INTEGER, PARAMETER :: AVBAND=2

! Local Variables

  INTEGER :: nobs(JPCHAN)
  INTEGER :: nscan(JPSCAN), nscanch(JPCHAN,JPSCAN)
  INTEGER :: nscanchb(JPCHAN,JPSCAN,JBAND)

  REAL(KIND=LONG) :: vmean_abs(JPCHAN), vmean_dep(JPCHAN)
  REAL(KIND=LONG) :: vstd_abs(JPCHAN),  vstd_dep(JPCHAN)
 
  REAL(KIND=LONG) :: vmnsc(JPCHAN,JPSCAN), vstdsc(JPCHAN,JPSCAN)
  REAL(KIND=LONG) :: vmnscb(JPCHAN,JPSCAN,JBAND), vstdscb(JPCHAN,JPSCAN,JBAND)

  INTEGER :: nobst(JPCHAN)
  INTEGER :: nscant(JPSCAN), nscancht(JPCHAN,JPSCAN)
  INTEGER :: nscanchbt(JPCHAN,JPSCAN,JBAND)

  REAL(KIND=LONG) :: vmean_abst(JPCHAN), vmean_dept(JPCHAN)
  REAL(KIND=LONG) :: vstd_abst(JPCHAN),  vstd_dept(JPCHAN)
 
  REAL(KIND=LONG) :: vmnsct(JPCHAN,JPSCAN), vstdsct(JPCHAN,JPSCAN)
  REAL(KIND=LONG) :: vmnscbt(JPCHAN,JPSCAN,JBAND), vstdscbt(JPCHAN,JPSCAN,JBAND)

! Start of Routine.
! -----------------

  OPEN(11,FORM='UNFORMATTED')       ! Scan mean core arrays for N cycles
  OPEN(12,FORM='UNFORMATTED')       ! Total scan core array

  OPEN(13,FORM='UNFORMATTED')       ! Updated totals (output)

! Read Data from running sum file

  READ(12) nobst(:)
  READ(12) vmean_dept(:)
  READ(12) vstd_dept(:)
  READ(12) vmean_abst(:)
  READ(12) vstd_abst(:)

  READ(12) nscancht(:,:)
  READ(12) vmnsct(:,:)
  READ(12) vstdsct(:,:)

  READ(12) nscanchbt(:,:,:)
  READ(12) vmnscbt(:,:,:)
  READ(12) vstdscbt(:,:,:)

! Read Data to from new file

  READ(11) nobs(:)
  READ(11) vmean_dep(:)
  READ(11) vstd_dep(:)
  READ(11) vmean_abs(:)
  READ(11) vstd_abs(:)

  READ(11) nscanch(:,:)
  READ(11) vmnsc(:,:)
  READ(11) vstdsc(:,:)

  READ(11) nscanchb(:,:,:)
  READ(11) vmnscb(:,:,:)
  READ(11) vstdscb(:,:,:)

! Add arrays to form new set

  nobst(:)      = nobst(:)      + nobs(:)
  vmean_dept(:) = vmean_dept(:) + vmean_dep(:)
  vstd_dept(:)  = vstd_dept(:)  + vstd_dep(:)
  vmean_abst(:) = vmean_abst(:) + vmean_abs(:) 
  vstd_abst(:)  = vstd_abst(:)  + vstd_abs(:) 

  nscancht(:,:) = nscancht(:,:) + nscanch(:,:) 
  vmnsct(:,:)   = vmnsct(:,:)   + vmnsc(:,:)
  vstdsct(:,:)  = vstdsct(:,:)  + vstdsc(:,:)

  nscanchbt(:,:,:) = nscanchbt(:,:,:) + nscanchb(:,:,:) 
  vmnscbt(:,:,:)   = vmnscbt(:,:,:)   + vmnscb(:,:,:)
  vstdscbt(:,:,:)  = vstdscbt(:,:,:)  + vstdscb(:,:,:)

! Write sum to new file

  WRITE(13) nobst(:)
  WRITE(13) vmean_dept(:)
  WRITE(13) vstd_dept(:)
  WRITE(13) vmean_abst(:)
  WRITE(13) vstd_abst(:)

  WRITE(13) nscancht(:,:)
  WRITE(13) vmnsct(:,:)
  WRITE(13) vstdsct(:,:)

  WRITE(13) nscanchbt(:,:,:)
  WRITE(13) vmnscbt(:,:,:)
  WRITE(13) vstdscbt(:,:,:)

! Output number of obs for script

! WRITE(6,*) MAXVAL(nobst(:))

! End of Routine.
! ---------------

  CLOSE(11)
  CLOSE(12)
  CLOSE(13)

  END PROGRAM ADD_SCAN
