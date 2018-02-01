SUBROUTINE unique_reportno(ydodb, dbname)

! Assigns unique report numbers (reportno@hdr) accross all timeslots.
!
! This method piggybacks on uniqness of sequence numbers (seqno@hdr) produced by
! REPROD_SEQNO routine (Note: doesn't work for ODB_REPRODUCIBLE_SEQNO=-1).
!
! We are assuming that @hdr rows, which are part of the same report (e.g.
! radiosonde batches), have their reportno@hdr set to non-NULL value - this is
! usually done in bufr2odb or some other upstream application. Note that we
! can't use lat/lon and date/time columns directly since their original values
! are no longer available.
!
! Author: Tomas Kral

USE PARKIND1  ,ONLY : JPIM     ,JPRD
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMANCS   ,ONLY : NMDI

USE ODB_MODULE
USE DBASE_MOD, ONLY : DBASE
USE IFS_DBASE_VIEW_MOD, ONLY : IFS_DBASE_VIEW
USE LL_MOD,    ONLY : LL

IMPLICIT NONE

CLASS(DBASE), intent(inout)  :: ydodb
character(len=*), intent(in) :: dbname

integer(kind=jpim) :: i, iret
integer(kind=jpim) :: seqno, prev_seqno
integer(kind=jpim) :: reportno, prev_reportno
real(kind=jprd)    :: statid, prev_statid
integer(kind=jpim) :: reportype, prev_reportype
type(ifs_dbase_view)   :: robhdr
type(ll)           :: where_conds
real(kind=jprd)    :: zhook_handle

if (lhook) call dr_hook('unique_reportno', 0, zhook_handle)

if (ODBMP_myproc == 1) then
  write (0,'(a)') ': UNIQUE_REPORTNO: db=' // trim(dbname)
end if

call where_conds%append('$replicate_PE', -1.0_jprd)
iret = ydodb%select("unique_reportno", robhdr, params_ll=where_conds)
call robhdr%setup_col_pointers()

if (robhdr%nrows > 0) then
  prev_seqno     = robhdr%hdr%seqno(1)
  prev_reportno  = robhdr%hdr%reportno(1)
  prev_statid    = robhdr%hdr%statid(1)
  prev_reportype = robhdr%hdr%reportype(1)
  robhdr%hdr%reportno(1) = prev_seqno
end if

do i = 2, robhdr%nrows
  seqno     = robhdr%hdr%seqno(i)
  reportno  = robhdr%hdr%reportno(i)
  statid    = robhdr%hdr%statid(i)
  reportype = robhdr%hdr%reportype(i)
  if (reportno /= NMDI &
      & .and. reportno  == prev_reportno &
      & .and. statid    == prev_statid   &
      & .and. reportype == prev_reportype) then
    robhdr%hdr%reportno(i) = prev_seqno
  else
    prev_seqno     = seqno
    prev_reportno  = reportno
    prev_statid    = statid
    prev_reportype = reportype
    robhdr%hdr%reportno(i) = seqno
  end if
end do

iret = ydodb%put(robhdr)
call where_conds%destroy()

if (lhook) call dr_hook('unique_reportno', 1, zhook_handle)

END SUBROUTINE unique_reportno
