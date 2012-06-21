subroutine comtide(ptide,ksign)

!**** *comtide * - communicate and gather tidal array on one PE

!     Purpose.
!     --------


!**   Interface.
!     ----------
!        *call* *comtide(ptide,ksign)*

!        Explicit arguments :  ptide : tidal array (input/output)
!        --------------------  ksign : +1 in sutide.F  -1 in updtide.F

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        MPL_SEND, MPL_RECV  -  communication interface

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Lars Isaksen 95-03-15

!     Modifications.
!     --------------
!        D.Dent     : 00-09-01  MPE to MPL conversion

!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMCT0   , ONLY : NPROC    ,NPRTRV
USE YOMMP    , ONLY : NPRCIDS  ,MYSETV   ,MYSETW   ,NPROCM   ,&
            &NUMVMO   ,NVMODIST
USE YOMNMIA  , ONLY : NVMOD    ,NTIDL    ,NTIDMAX  ,NVMODPP
USE YOMTAG   , ONLY : MTAGTIDE
USE YOMMPI   , ONLY : MREALT
USE MPL_MODULE


IMPLICIT NONE

!     EXTERNAL INTEGER FUNCTIONS
INTEGER_M, EXTERNAL :: ilogids



!     DUMMY INTEGER SCALARS
INTEGER_M :: ksign


REAL_B :: ptide(nvmod,8*(ntidl+1),4*ntidmax)

REAL_B :: ztide(nvmod,8*(ntidl+1),4*ntidmax)

!     LOCAL INTEGER SCALARS
INTEGER_M :: ia, iaset, ib, ibflen, ibset, ierr, ilrecv,&
             &imodes, invmo, irecv, irecvid, isend, it, &
             &itag, itag1, iwaves, jl, jlend, jlsta, jm, &
             &jnumvmo, jrec

!     LOCAL LOGICAL SCALARS
LOGICAL :: llboth

!     ------------------------------------------------------------------

!*       0.    Some initializations
!              --------------------
itag = mtagtide
ibflen = nvmod*8*(ntidl+1)*4*ntidmax

if (nprocm(1) == mysetw.and.nprocm(2) == mysetw) then
  llboth = .true.
  iwaves = 1
elseif (nprocm(1) == mysetw.or.nprocm(2) == mysetw) then
  llboth = .false.
  iwaves = 2
else
  return
endif

imodes=0
do jm=1,nprtrv
  if (numvmo(jm) > 0) imodes=imodes+1
enddo

if (ksign == -1) then

  if (nprocm(1) == mysetw.and.nvmodist(1,mysetv) == 1) then
    do jrec=1,iwaves*imodes-1
      CALL MPL_RECV(ztide(1:ibflen,1,1),KTAG=ITAG, &
       & KOUNT=ILRECV,KFROM=irecvid,CDSTRING='COMTIDE:')
      if (ilrecv /= ibflen) call abor1(' comtide : Error in recv')
      irecv=ilogids(irecvid,nproc,1,1)
      call pe2set(irecvid,ia,ib,iaset,ibset)
      if (llboth) then
        jlsta=1
        jlend=8*(ntidl+1)
      elseif (nprocm(1) == iaset) then
        jlsta=1
        jlend=4*(ntidl+1)
      elseif (nprocm(2) == iaset) then
        jlsta=4*(ntidl+1)+1
        jlend=8*(ntidl+1)
      else
        call abor1(' comtide : Inconsistent recv')
      endif

      do jm=2,4*ntidmax
        do jnumvmo=1,numvmo(ibset)
          invmo=nvmodist(jnumvmo,ibset)
          do jl=jlsta,jlend
            ptide(invmo,jl,jm)=ztide(invmo,jl,jm)
          enddo
        enddo
      enddo
    enddo
  else
    isend=nprocm(1)
    CALL MPL_SEND(PTIDE(1:IBFLEN,1,1),KDEST=NPRCIDS(ISEND),KTAG=MTAGTIDE, &
             &   CDSTRING='COMTIDE:')
  endif

elseif (ksign == +1) then

  itag1 = mtagtide+1
  if (nprocm(1) == mysetw.and.nvmodist(1,mysetv) == 1) then

! This processor receives data and distribute it to other PE's

    do jm=1,imodes-1
      call set2pe(isend,0,0,nprocm(1),jm)
      CALL MPL_SEND(PTIDE(1:IBFLEN,1,1),KDEST=NPRCIDS(ISEND),KTAG=ITAG1, &
             &   CDSTRING='COMTIDE:')
    enddo
    if (.not.llboth) then
      do jm=1,imodes
        call set2pe(isend,0,0,nprocm(1),jm)
        CALL MPL_SEND(PTIDE(1:IBFLEN,1,1),KDEST=NPRCIDS(ISEND),KTAG=ITAG1, &
             &   CDSTRING='COMTIDE:')
      enddo
    endif
  else if(nvmodpp > 0) then
    CALL MPL_RECV(PTIDE(1:ibflen,1,1),KTAG=ITAG1, &
     & KOUNT=ILRECV,CDSTRING='COMTIDE:')
    if (ilrecv /= ibflen) call abor1(' comtide : Error in recv')
  endif
endif

end
