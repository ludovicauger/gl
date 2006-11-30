Program Excludebufr
USE PARKIND1  ,ONLY : JPIM     ,JPRB
#ifdef NAG
use f90_unix_env,  only: iargc, getarg
use f90_unix_proc, only: exit
#endif
implicit none
!
! This program excludes BUFR-messages by their sequence number.
! Sequence numbers are given as ASCII input.
!
! Usage: Excludebufr inbufr outbufr < sequence_file
!
! Format of sequence file:
!
! Line       1: No. of sequences to follows (N)
! Lines 2..N+1: BUFR-message no's to exclude
! All lines can be read with ftn free format as well.
!

INTEGER(KIND=JPIM), parameter :: msglen = 200000
INTEGER(KIND=JPIM) msg(msglen)
character(len=255) inbufr, outbufr
INTEGER(KIND=JPIM) in, out, numargs
INTEGER(KIND=JPIM) minseq, maxseq, rcin, rcout
INTEGER(KIND=JPIM) j, actlen, nseq
#ifndef NAG
INTEGER(KIND=JPIM), external :: iargc
#endif
INTEGER(KIND=JPIM), allocatable :: seqlist(:)
logical, allocatable :: exclude(:)

numargs = iargc()
if (numargs /= 2) then
  write(0,*)'Usage: Excludebufr inbufr outbufr < sequence_file'
  call exit(1)
endif

call getarg(1,inbufr)
call getarg(2,outbufr)

read(*,*,end=9999,err=9999) nseq
if (nseq > 0) then
  allocate(seqlist(nseq))
  read(*,*,end=9999,err=9999) seqlist(:)
  minseq = max(1,minval(seqlist))
  maxseq = max(minseq,maxval(seqlist))
else
  minseq = 0
  maxseq = 0
endif

allocate(exclude(minseq:maxseq))
exclude(:) = .FALSE.
where (seqlist(:) >= minseq .and. seqlist(:) <= maxseq)
  exclude(seqlist(:)) = .TRUE.
end where

CALL pbopen(in, inbufr, 'r', rcin)
write(0,*)'Opening BUFR-file "'//trim(inbufr)//'" for reading ...'
if (rcin < 0) goto 9999
CALL pbopen(out, outbufr, 'w', rcout)
write(0,*)'Opening BUFR-file "'//trim(outbufr)//'" for writing ...'
if (rcout < 0) goto 9999

j = 0
LOOP: do
      CALL pbbufr(in, msg, msglen * 4, actlen, rcin)
      if (rcin < 0) goto 9999
      j = j + 1
      if (j >= minseq .and. j <= maxseq) then
         if (exclude(j)) then
           write(0,*) '***Excluding message #',j
           cycle LOOP
         endif
      endif
      CALL pbwrite(out, msg, actlen, rcout)
      if (rcout < 0) goto 9999
enddo LOOP

CALL pbclose(in, rcin)
CALL pbclose(out, rcout)
 9999 continue
END Program Excludebufr
