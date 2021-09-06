! Library:grdy $RCSfile: GRWEIGHT.f,v $, $Revision: 1.1 $
! checked in by $Author: GerardCats $ at $Date: 2002/03/11 07:56:'v' $
! $State: Exp $, $Locker:  $
! $Log: GRWEIGHT.f,v $
! Revision 1.1  2002/03/11 07:56:'v'  GerardCats
! (HIRLAM version 5.1.4)
! From grdy
!
! Revision 1.1  2002/01/14 08:09:41  ERodriguez
! (HIRLAM version 5.1.3)
! Initial version
!
!<A NAME="header">

      subroutine grweight (nx,ny,ntyp,if1,if2,if3,                      &
     &                     if4,if5,varave,fini,fout,fraci,wfrsum)
!
! computes a gridaverage field from values in specified subareas
!c input:
! if1,if2,if3,if4 if5 = 0 or 1 gives what subareas to be averaged
!c varave - value use glkind, only: jpim,jprb
!c varave - value used as output if averaged subareas are zero
!c fini - field to be averaged; fraci - subarea fractions
!c output:
!c fout - averaged field
!c work area: wfrsum

      use glkind, only: jpim,jprb
      implicit none
      integer(kind=jpim) nx,ny,ntyp,if1,if2,if3,if4,if5,il,im,it
      real(kind=jprb) fini(nx,ny,ntyp),fraci(nx,ny,ntyp),               &
     &     fout(nx,ny),wfrsum(nx,ny),varave
      integer(kind=jpim),parameter :: mtyp=5
      integer(kind=jpim) :: iif(mtyp)
!
      if(ntyp .ne. 5)then
         write(0,'(a)')'error ntyp .ne. 5 in grweight'
         call abort
      endif

      iif(1)=if1
      iif(2)=if2
      iif(3)=if3
      iif(4)=if4
      iif(5)=if5

      do il=1,nx
      do im=1,ny
      fout(il,im)=0._jprb
      wfrsum(il,im)=0._jprb
      enddo
      enddo
!
      do it=1,ntyp
      do il=1,nx
      do im=1,ny
      fout(il,im)=fout(il,im)+float(iif(it))*fraci(il,im,it)*            &
     &            fini(il,im,it)
      wfrsum(il,im)=wfrsum(il,im)+float(iif(it))*fraci(il,im,it)
      enddo
      enddo
      enddo

      do il=1,nx
      do im=1,ny
      if(wfrsum(il,im) .gt. 0.001_jprb)then
      fout(il,im)=fout(il,im)/wfrsum(il,im)
      else
      fout(il,im)=varave
      endif
      enddo
      enddo
!
      return
      end subroutine grweight
