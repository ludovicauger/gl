c Library:grdy $RCSfile: GRWEIGHT.f,v $, $Revision: 1.1 $
c checked in by $Author: GerardCats $ at $Date: 2002/03/11 07:56:'v' $
c $State: Exp $, $Locker:  $
c $Log: GRWEIGHT.f,v $
c Revision 1.1  2002/03/11 07:56:'v'  GerardCats
c (HIRLAM version 5.1.4)
c From grdy
c
c Revision 1.1  2002/01/14 08:09:41  ERodriguez
c (HIRLAM version 5.1.3)
c Initial version
c
C<A NAME="header">

      subroutine grweight (nx,ny,ntyp,if1,if2,if3,
     +                     if4,if5,varave,fini,fout,fraci,wfrsum)
c
c computes a gridaverage field from values in specified subareas
cc input:
c if1,if2,if3,if4 if5 = 0 or 1 gives what subareas to be averaged
cc varave - value use glkind, only: jpim,jprb
cc varave - value used as output if averaged subareas are zero
cc fini - field to be averaged; fraci - subarea fractions
cc output:
cc fout - averaged field
cc work area: wfrsum

      use glkind, only: jpim,jprb
      implicit none
      integer(kind=jpim) nx,ny,ntyp,if1,if2,if3,if4,if5,il,im,it
      real(kind=jprb) fini(nx,ny,ntyp),fraci(nx,ny,ntyp),
     +     fout(nx,ny),wfrsum(nx,ny),varave
      integer(kind=jpim) mtyp
      parameter (mtyp=5)
      integer(kind=jpim) if(mtyp)
c
      if(ntyp .ne. 5)then
         write(0,'(a)')'error ntyp .ne. 5 in grweight'
         call abort
      endif

      if(1)=if1
      if(2)=if2
      if(3)=if3
      if(4)=if4
      if(5)=if5

      do il=1,nx
      do im=1,ny
      fout(il,im)=0._jprb
      wfrsum(il,im)=0._jprb
      enddo
      enddo
c
      do it=1,ntyp
      do il=1,nx
      do im=1,ny
      fout(il,im)=fout(il,im)+float(if(it))*fraci(il,im,it)*
     $            fini(il,im,it)
      wfrsum(il,im)=wfrsum(il,im)+float(if(it))*fraci(il,im,it)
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
c
      return
      end
