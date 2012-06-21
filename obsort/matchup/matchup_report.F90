SUBROUTINE matchup_report(log_io, CCMA, ECMA,error_code)


USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE YOMCMHDR , ONLY : NCMHLN   ,NCMBLN   ,NCMONM   ,NCMNLV   ,&
            &NCMRFL   ,NCMRST   ,NCMREV1  ,NCMRBLE  ,NCMHFLN
USE yomcmbdy , ONLY : NCMESQN  ,NCMOMN
USE yomnumc, ONLY   : RMDI
USE yomstdin, ONLY  : FINTRAJ_ECMA


IMPLICIT NONE

INTEGER(KIND=JPIM), intent(in) :: log_io
REAL(KIND=JPRB), intent(in)    :: CCMA(:)
REAL(KIND=JPRB), intent(inout) :: ECMA(:)
INTEGER(KIND=JPIM), intent(out):: error_code

! === END OF INTERFACE BLOCK ===
INTEGER(KIND=JPIM) :: j, k

INTEGER(KIND=JPIM) :: i_ptrCcma, report_len_Ccma, obs_seqno_Ccma
INTEGER(KIND=JPIM) :: fix_header_len_Ccma, opt_header_len_Ccma
INTEGER(KIND=JPIM) :: header_len_Ccma, body_len_Ccma, nbodies_Ccma
INTEGER(KIND=JPIM) :: body_seqno_Ccma

INTEGER(KIND=JPIM) :: i_ptrEcma, report_len_Ecma, obs_seqno_Ecma
INTEGER(KIND=JPIM) :: fix_header_len_Ecma, opt_header_len_Ecma
INTEGER(KIND=JPIM) :: header_len_Ecma, body_len_Ecma, nbodies_Ecma
INTEGER(KIND=JPIM) :: body_seqno_Ecma

INTEGER(KIND=JPIM) :: header_flags_Ccma(4)
INTEGER(KIND=JPIM) :: header_flags_Ecma(4)

!-----------------------------------------------------------------------

i_ptrCcma = 0
report_len_Ccma = size(CCMA)
obs_seqno_Ccma  = CCMA(i_ptrCcma + NCMONM)
header_len_Ccma = CCMA(i_ptrCcma + NCMHLN)
fix_header_len_Ccma = CCMA(i_ptrCcma + NCMHFLN)
opt_header_len_Ccma = header_len_Ccma - fix_header_len_Ccma
body_len_Ccma   = CCMA(i_ptrCcma + NCMBLN)
nbodies_Ccma    = CCMA(i_ptrCcma + NCMNLV)
body_seqno_Ccma = 0

i_ptrEcma = 0
report_len_Ecma = size(ECMA)
obs_seqno_Ecma  = ECMA(i_ptrEcma + NCMONM)
header_len_Ecma = ECMA(i_ptrEcma + NCMHLN)
fix_header_len_Ecma = ECMA(i_ptrEcma + NCMHFLN)
opt_header_len_Ecma = header_len_Ecma - fix_header_len_Ecma
body_len_Ecma   = ECMA(i_ptrEcma + NCMBLN)
nbodies_Ecma    = ECMA(i_ptrEcma + NCMNLV)
body_seqno_Ecma = 0

!-----------------------------------------------------------------------

error_code = 0

if (obs_seqno_Ccma /= obs_seqno_Ecma) then
  write(log_io,*)'*** Error in MATCHUP_REPORT: Obs. seqno''s disagree'
  error_code = error_code + 1
endif

if (header_len_Ccma /= header_len_Ecma) then
  write(log_io,*)'*** Error in MATCHUP_REPORT: Header lengths disagree'
  error_code = error_code + 1
endif

if (opt_header_len_Ccma /= opt_header_len_Ecma) then
  write(log_io,*)&
   &'*** Error in MATCHUP_REPORT: '//&
   &'Optional header lengths disagree'
  error_code = error_code + 1
endif

if (body_len_Ccma /= body_len_Ecma) then
  write(log_io,*)'*** Error in MATCHUP_REPORT: Fixed body lengths disagree'
  error_code = error_code + 1
endif

if (nbodies_Ccma > nbodies_Ecma) then
  write(log_io,*)&
   &'*** Error in MATCHUP_REPORT: More bodies/levels in CCMA '//&
   &'than in the ECMA-report'
  error_code = error_code + 1
endif

!-----------------------------------------------------------------------

if (error_code == 0) then

!**   Update report flags, status, events and blacklist event in the header

  i_ptrCcma  = 0
  header_flags_Ccma(1) = CCMA(i_ptrCcma + NCMRFL)
  header_flags_Ccma(2) = CCMA(i_ptrCcma + NCMRST)
  header_flags_Ccma(3) = CCMA(i_ptrCcma + NCMREV1)
  header_flags_Ccma(4) = CCMA(i_ptrCcma + NCMRBLE)

  i_ptrEcma  = 0
  header_flags_Ecma(1) = ECMA(i_ptrEcma + NCMRFL)
  header_flags_Ecma(2) = ECMA(i_ptrEcma + NCMRST)
  header_flags_Ecma(3) = ECMA(i_ptrEcma + NCMREV1)
  header_flags_Ecma(4) = ECMA(i_ptrEcma + NCMRBLE)

  do j=1,size(header_flags_Ecma)
    header_flags_Ecma(j) = IOR(header_flags_Ecma(j),header_flags_Ccma(j))
  enddo

  i_ptrEcma  = 0
  ECMA(i_ptrEcma + NCMRFL)  = header_flags_Ecma(1)
  ECMA(i_ptrEcma + NCMRST)  = header_flags_Ecma(2)
  ECMA(i_ptrEcma + NCMREV1) = header_flags_Ecma(3)
  ECMA(i_ptrEcma + NCMRBLE) = header_flags_Ecma(4)

!**   === NEW (6/8/98 by Sami Saarinen/Erik Andersson) ===
!     Update optional header part

  i_ptrCcma = fix_header_len_Ccma
  i_ptrEcma = fix_header_len_Ecma

  ECMA(i_ptrEcma + 1:i_ptrEcma + opt_header_len_Ecma) =&
   &CCMA(i_ptrCcma + 1:i_ptrCcma + opt_header_len_Ccma) 

!**   Update bodies

  do j=1,nbodies_Ccma
    i_ptrCcma  = header_len_Ccma + (j-1)*body_len_Ccma
    body_seqno_Ccma = CCMA(i_ptrCcma + NCMESQN)
    i_ptrEcma  = header_len_Ecma + (body_seqno_Ccma-1)*body_len_Ecma
    body_seqno_Ecma = ECMA(i_ptrEcma + NCMESQN)

    if (body_seqno_Ccma /= body_seqno_Ecma) then
      write(log_io,*)&
       &'*** Error in MATCHUP_REPORT: Body seqnos disagree '//&
       &' at body#',j
      error_code = error_code + 1
      exit             ! do j=1,nbodies_Ccma
    endif

!**   Update the ECMA-section with the CCMA-section

!**   A patch for Verification of the Screening:

!     Original coding up to CY18R6 (inclusive):
!            ECMA(i_ptrEcma + 1:i_ptrEcma + body_len_Ecma) = 
!     $      CCMA(i_ptrCcma + 1:i_ptrCcma + body_len_Ccma) 


!     Purpose: To prevent an ECMA-word becoming an RMDI/NMDI again.

!     Reason: An ECMA-body may have some individual words updated
!     during the final trajectory run, which were not updated in the
!     CCMA. 
!     The offending word might for example be the final high resolution 
!     analysis departure.

!     Sami Saarinen/Heikki Jarvinen, 11/05/1998 : Original
!     Sami Saarinen/Heikki Jarvinen, 20/10/1998 : Fix due to ECMA-fin.traj.
!     Sami Saarinen                  03/04/2000 : abs()'s added to if-tests


    if (FINTRAJ_ECMA) then
!--   Skip word NCMOMN, since the ECMA contains now the most latest value
      do k=1,NCMOMN-1
        if (abs(CCMA(i_ptrCcma + k)) /= abs(RMDI)) then
          ECMA(i_ptrEcma + k) = CCMA(i_ptrCcma + k)
        endif
      enddo
      do k=NCMOMN+1,body_len_Ccma
        if (abs(CCMA(i_ptrCcma + k)) /= abs(RMDI)) then
          ECMA(i_ptrEcma + k) = CCMA(i_ptrCcma + k)
        endif
      enddo
    else
!--   Regular case with CCMA used in the final trajectory
      do k=1,body_len_Ccma
        if (abs(CCMA(i_ptrCcma + k)) /= abs(RMDI)) then
          ECMA(i_ptrEcma + k) = CCMA(i_ptrCcma + k)
        endif
      enddo
    endif

  enddo
endif


!-----------------------------------------------------------------------

if (error_code > 0) then
  write(log_io,*)'MATCHUP_REPORT: There were ',error_code,' errors'
  write(log_io,*)'### NCMONM =',NCMONM
  write(log_io,*)'### NCMHLN =',NCMHLN
  write(log_io,*)'### NCMBLN =',NCMBLN
  write(log_io,*)'### NCMNLV =',NCMNLV
  write(log_io,*)'### NCMESQN=',NCMESQN
  write(log_io,*)'###       i_ptrCcma =',i_ptrCcma
  write(log_io,*)'### report_len_Ccma =',report_len_Ccma
  write(log_io,*)'###  obs_seqno_Ccma =',obs_seqno_Ccma
  write(log_io,*)'### header_len_Ccma =',header_len_Ccma
  write(log_io,*)'###   body_len_Ccma =',body_len_Ccma
  write(log_io,*)'###    nbodies_Ccma =',nbodies_Ccma
  write(log_io,*)'### body_seqno_Ccma =',body_seqno_Ccma
  write(log_io,*)'###       i_ptrEcma =',i_ptrEcma
  write(log_io,*)'### report_len_Ecma =',report_len_Ecma
  write(log_io,*)'###  obs_seqno_Ecma =',obs_seqno_Ecma
  write(log_io,*)'### header_len_Ecma =',header_len_Ecma
  write(log_io,*)'###   body_len_Ecma =',body_len_Ecma
  write(log_io,*)'###    nbodies_Ecma =',nbodies_Ecma
  write(log_io,*)'### body_seqno_Ecma =',body_seqno_Ecma
endif

END SUBROUTINE matchup_report
