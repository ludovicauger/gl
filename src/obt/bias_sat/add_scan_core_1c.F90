  PROGRAM ADD_SCAN

! To add together a list of scan 'core' files.
! List of files is given in standard input, output of added files
!  to unit 13

  USE MOD_RAD_BIAS_1C

  IMPLICIT NONE

  INTEGER, PARAMETER :: JPNY=27
  INTEGER, PARAMETER :: JPCHAN=27
  INTEGER, PARAMETER :: JPSCAN=30
  
  INTEGER, PARAMETER :: JBAND=18
  INTEGER, PARAMETER :: BOFF = JBAND/2 + 1
  REAL,    PARAMETER :: BDIV = 180.0/JBAND + 0.0001

  INTEGER, PARAMETER :: AVBAND=2

! Local Variables

  CHARACTER(LEN=100) :: file_in

  INTEGER :: nobs(JPCHAN)
  INTEGER :: nscan(JPSCAN), nscanch(JPCHAN,JPSCAN)
  INTEGER :: nscanchb(JPCHAN,JPSCAN,JBAND)

  REAL(KIND=JPIL) :: vmean_abs(JPCHAN), vmean_dep(JPCHAN)
  REAL(KIND=JPIL) :: vstd_abs(JPCHAN),  vstd_dep(JPCHAN)
 
  REAL(KIND=JPIL) :: vmnsc(JPCHAN,JPSCAN), vstdsc(JPCHAN,JPSCAN)
  REAL(KIND=JPIL) :: vmnscb(JPCHAN,JPSCAN,JBAND), vstdscb(JPCHAN,JPSCAN,JBAND)

  INTEGER :: nobst(JPCHAN)
  INTEGER :: nscant(JPSCAN), nscancht(JPCHAN,JPSCAN)
  INTEGER :: nscanchbt(JPCHAN,JPSCAN,JBAND)

  REAL(KIND=JPIL) :: vmean_abst(JPCHAN), vmean_dept(JPCHAN)
  REAL(KIND=JPIL) :: vstd_abst(JPCHAN),  vstd_dept(JPCHAN)
 
  REAL(KIND=JPIL) :: vmnsct(JPCHAN,JPSCAN), vstdsct(JPCHAN,JPSCAN)
  REAL(KIND=JPIL) :: vmnscbt(JPCHAN,JPSCAN,JBAND), vstdscbt(JPCHAN,JPSCAN,JBAND)

! Start of Routine.
! -----------------

! Initialize summ arrays
!-------------------------
  nobst(:)=0
  vmean_dept(:)=0.
  vstd_dept(:)=0.
  vmean_abst(:)=0.
  vstd_abst(:)=0.

  nscancht(:,:)=0
  vmnsct(:,:)=0.
  vstdsct(:,:)=0.

  nscanchbt(:,:,:)=0
  vmnscbt(:,:,:)=0.
  vstdscbt(:,:,:)=0.
  
read_loop: DO
  READ(5,'(a)',END=100) file_in

  OPEN(11,file=TRIM(file_in),FORM='UNFORMATTED')       ! Scan mean core arrays for N cycles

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

  CLOSE(11)

! Add arrays to running mean new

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

  ENDDO read_loop

100 CONTINUE

! Write sum to new file

  OPEN(13,FORM='UNFORMATTED')       ! Updated totals (output)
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
  CLOSE(13)

! Output number of obs for script

  WRITE(6,*) MAXVAL(nobst(:))

! End of Routine.
! ---------------

  END PROGRAM ADD_SCAN
