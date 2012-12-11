  subroutine buget_opera_imeta(ktdexl,ktdexp,&
     &      cnames,cunits,kel,values,ktdexl_meta,&
     &      ktdexp_meta,cnames_meta,cunits_meta,values_meta,&
     &      verbosity)
!
!**** *buget_opera_imeta*
!
!
!     Purpose.
!     --------
!          apply delayed repetitions to get full image
!
!
!**   Interface.
!     ----------
!
!          *call* *buget_opera_imeta(ktdexl,ktdexp,
!                  cnames,cunits,kel,values,ktdexl_meta,
!                  ktdexp_meta,cnames_meta,cunits_meta,values_meta
!
!        input :
!               *ksec1*      -  an integer array of at least 40 words containing bufr section 1
!               *ktdexl*     -  an integer variable containing number of expanded data descriptors
!               *ktdexp*     -  an integer array containing the list of ktdexl data descriptors
!               *cnames*     -  a character*64  array of jelem containing element names
!               *cunits*     -  a character*24 array of jelem containig bufr table b units
!               *jelem*      -  an integer containing expected number of expanded elements
!               *kel*      -  an integer containing expected number of data elelemnts
!               *values*     -  a real array containing expanded values
!               *cvals*      -  a character*80 array containing character values
!        output:
!               *ktdexl_meta* - an integer variable containing number of expanded data descriptors
!               *ktdexp_meta* - an integer array containing the list of ktdexl_meta data descriptors
!               *cnames_meta* - a character*64  array of jelem containing element names
!               *cunits_meta* - a character*24 array of jelem containig bufr table b units
!               *values_meta* - a real array containing expanded values
!               *cvals_meta*  - a character*80 array containing character values
!               *kerr*    -  returned error code
!
!     Method.
!     -------
!
!           none.
!
!
!     Externals.
!     ----------
!
!
!     Reference.
!     ----------
!
!          none.
!
!     Author.
!     -------
!
!          M. Dragosavac    *ECMWF*       02/04/2008
!
!
!     modifications.
!     --------------
!
!          none.
!
!
      implicit none
!
!
#     include "parameter.h"
!     
      integer   ktdexp(*)
      integer   ktdexp_meta(*)
      integer   irow
      integer   iimg
      integer   image_start
      integer   ktdexl
      integer   ktdexl_meta
      integer   i
      real*8    values_meta(*)
!
      character(len=64) cnames(*),cnames_meta(*)
      character(len=24) cunits(*),cunits_meta(*)
!
      integer,intent(in)  :: verbosity
      integer kel
      real*8 values(jwork)
!
!     ------------------------------------------------------------------
!
      irow=0
      do i=1,ktdexl
      if(ktdexp(i).eq.005031) then
         irow=irow+1
      end if
      end do

      iimg=0
      do i=1,ktdexl
      if(ktdexp(i).eq.002135) then
         iimg=iimg+1
      end if
      end do
!
      print*,'total number of images=',iimg
      if ( verbosity > 1 ) print*,'number rows per image =',irow/iimg

      do i=2,ktdexl
       if(ktdexp(i).eq.005031.and.ktdexp(i-1).eq.031002) then
         image_start=i-1
         go to 100
       end if
      end do
!
 100  continue
!
      do i=1,image_start-1
        ktdexp_meta(i)=ktdexp(i)
      end do

      ktdexl_meta=image_start-1
!
      if ( verbosity > 1 ) print*,'ktdexl_meta=',ktdexl_meta
      if ( verbosity > 1 ) print*,'image_start=',image_start
!
      do i=1,image_start-1
        values_meta(i)=values(i)
        cnames_meta(i)=cnames(i)
        cunits_meta(i)=cunits(i)
      end do
!     ------------------------------------------------------------------
      return
      end subroutine buget_opera_imeta
