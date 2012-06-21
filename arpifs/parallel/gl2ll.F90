subroutine gl2ll(kglatno,kglonno,kpe,klolatno,klolonno)

!****   gl2ll  ****  routine to convert from global lat/lon numbers
!                                          to local lat/lon numbers

!       purpose
!       -------

!**     Interface.
!       ----------
!         *call* *gl2ll(...) 

!        Explicit arguments : 
!        --------------------
!                kglatno  - global latitude number  (input)
!                kglonno  - global longitude number  (input)
!                kpe      - PE to whom the point belongs (output)
!                klolatno - local latitude number (output)
!                klolatno - local latitude number (output)

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Externals.   None.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        MPP Group *ECMWF*


!     Modifications.
!     --------------
!         Original   : 96-04-04


#include "tsmbkind.h"

USE YOMMP    , ONLY : NSTA     ,NONL     ,NPTRFRSTLAT,NFRSTLAT ,NLSTLAT
USE YOMCT0   , ONLY : NPRGPNS  ,NPRGPEW


IMPLICIT NONE


INTEGER_M,intent(in)  :: kglatno, kglonno
INTEGER_M,intent(out) :: kpe, klolatno, klolonno

! === END OF INTERFACE BLOCK ===

!     LOCAL INTEGER SCALARS
INTEGER_M :: iaset, ibset, iend, ifirst, igl1, igl2, igloff, ist, ja, jb, jgl


! find first a-set

iaset=1
do ja=1,nprgpns
  igloff=nptrfrstlat(ja)
  if(ja > 1) then
    if(nlstlat(ja-1) == nfrstlat(ja)) then
      ifirst=nlstlat(ja-1)
      if(kglatno > ifirst) then
        iaset=ja
      elseif (kglatno == ifirst) then
        do jb=1,nprgpew
          if(nonl(igloff,jb) > 0.and.nsta(igloff,jb) <= kglonno) iaset=ja
        enddo
      endif
    else
      ifirst=nlstlat(ja-1)+1
      if(kglatno >= ifirst) iaset=ja
    endif
  endif
enddo

!  find the b-set

ibset=-999
igloff=nptrfrstlat(iaset)
igl1  =nfrstlat(iaset)
igl2  =nlstlat(iaset)
do jgl=igl1,igl2
  if(jgl == kglatno) then
    do jb=1,nprgpew
      ist=nsta(igloff+jgl-igl1,jb)
      iend=nsta(igloff+jgl-igl1,jb)+nonl(igloff+jgl-igl1,jb)-1
      if(kglonno >= ist.and.kglonno <= iend) then
        ibset=jb
        klolonno=kglonno-ist+1
      endif
    enddo
  endif
enddo

if(iaset <= 0.or.iaset > nprgpns.or.ibset <= 0 &
 &.or.ibset > nprgpew) call abor1('gl2ll : error')
klolatno=kglatno-nfrstlat(iaset)+1

!     find the PE that owns the grid point

call set2pe(kpe,iaset,ibset,0,0)

return
end


