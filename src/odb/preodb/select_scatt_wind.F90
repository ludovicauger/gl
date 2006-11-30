subroutine select_scatt_wind(io, &
                          a, nra_a, nrows_a, ncols_a, &
                          jp_seqno, jp_varno, jp_depar, &
                          ref_varno, &
                          boxid)
USE PARKIND1  ,ONLY : JPIM     ,JPRB

use odb_module

implicit none

INTEGER(KIND=JPIM), intent(in)    :: io, jp_seqno, jp_varno, jp_depar, ref_varno
INTEGER(KIND=JPIM), intent(in)    :: nra_a, nrows_a, ncols_a
REAL(KIND=JPRB), intent(in)    :: a(nra_a, 0:ncols_a)
INTEGER(KIND=JPIM), intent(inout) :: boxid(nrows_a)
REAL(KIND=JPRB) :: DEP1, DUDEP1, DVDEP1
REAL(KIND=JPRB) :: DEP2, DUDEP2, DVDEP2
logical :: select_first_pair
INTEGER(KIND=JPIM) :: j, prev_seqno, seqno, varno

if (mod(nrows_a,4) /= 0) then
  CALL ODB_abort('SELECT_SCATT_WIND', &
                 'No. of selected rows not divisible by 4', &
                 nrows_a)
endif

prev_seqno = -1
j = 1
LOOP: do while (j < nrows_a)
  seqno = a(j, jp_seqno)
  varno = a(j, jp_varno)
  if (prev_seqno /= seqno) then
    prev_seqno = seqno

    DUDEP1 = a(j  , jp_depar) 
    DVDEP1 = a(j+1, jp_depar)
    DUDEP2 = a(j+2, jp_depar) 
    DVDEP2 = a(j+3, jp_depar)

    DEP1=DUDEP1*DUDEP1+DVDEP1*DVDEP1
    DEP2=DUDEP2*DUDEP2+DVDEP2*DVDEP2

    select_first_pair = (DEP1 <= DEP2)

    if (select_first_pair) then
      if (varno == ref_varno) then ! U1-case
        ! Retain U1
        boxid(j+1) = -1 ! V1
        boxid(j+2) = -1 ! U2
        boxid(j+3) = -1 ! V2
      else
        boxid(j  ) = -1 ! U1
        ! Retain V1
        boxid(j+2) = -1 ! U2
        boxid(j+3) = -1 ! V2
      endif
    else
      if (varno == ref_varno) then ! U1-case
        boxid(j  ) = -1 ! U1
        boxid(j+1) = -1 ! V1
        ! Retain U2
        boxid(j+3) = -1 ! V2
      else
        boxid(j  ) = -1 ! U1
        boxid(j+1) = -1 ! V1
        boxid(j+2) = -1 ! U2
        ! Retain V2
      endif
    endif        
    j = j + 4
  else
    CALL ODB_abort('SELECT_SCATT_WIND', &
                   'Expecting seqno change at pos. in RC', &
                   j)
  endif
enddo LOOP

end subroutine select_scatt_wind
