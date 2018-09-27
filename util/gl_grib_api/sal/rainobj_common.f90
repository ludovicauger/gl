!========================================================================
      subroutine objects_common(var,nx,ny,value,mdv,nobj,sobj,iobj,jobj,&
     &     maxobj,maxgp)
!========================================================================

!------------------------------------------------------------------------
!     var       input   precipitation field
!     nx,ny     input   dimensions of array var
!     value     input   threshold value for definition of objects
!     mdv       input   missing data value for array var
!     nobj      output  number of objects found
!     sobj      output  1d-array with number of gp for each object
!     iobj      output  2d-array with i-index values for every object gp
!     jobj      output  2d-array with j-index values for every object gp
!
!     Author: H. Wernli                               Date: January 2006
!------------------------------------------------------------------------

      use glkind, only: jpim,jprb
      implicit none

      integer(kind=jpim)   nx,ny,maxobj,maxgp
      real(kind=jprb)      var(nx,ny)
      real(kind=jprb)      value,mdv
      integer(kind=jpim)   nobj
      integer(kind=jpim)   iobj(maxobj,maxgp),jobj(maxobj,maxgp),       &
     &                     sobj(maxobj)

      integer(kind=jpim)   maxdim,imax,jmax
      parameter (maxdim=900*900,imax=900,jmax=900)
      integer   checkind(maxdim)
      integer(kind=jpim)   checkfl(imax,jmax)
      integer(kind=jpim)   ncheck,in,iin
      integer(kind=jpim)   i,j,ii,jj

!     Reset variables
      checkfl=0
      nobj=0
      sobj=0
      iobj=0
      jobj=0

      do j=1,ny
         do i=1,nx

            if (checkfl(i,j) .eq. 1) goto 250

            if (var(i,j).lt.value) goto 250
!     write(*,*)i,j,' is examined'
            nobj=nobj+1
            if (nobj .ge. maxobj) then
               stop '*** maxobj in sal.f zu klein ***'
            endif

            sobj(nobj)=1
            ncheck=1
            iobj(nobj,1)=i
            jobj(nobj,1)=j
            checkind(1)=i+(j-1)*nx
            checkfl(i,j)=1

 120        continue
            do in=1,ncheck
               ii=mod(checkind(in)-1,nx)+1
               jj=int((checkind(in)-1)/nx)+1
               if (jj.eq.ny) goto 130
!     print*,var(ii,jj+1)
               if ((var(ii,jj+1).ne.mdv).and.                           &
     &              (var(ii,jj+1).ge.value)) then
                  if (checkfl(ii,jj+1) .ne. 1) then
                     ncheck=ncheck+1
                     sobj(nobj)=sobj(nobj)+1
                     checkfl(ii,jj+1)=1
                     iobj(nobj,sobj(nobj))=ii
                     jobj(nobj,sobj(nobj))=jj+1
                     checkind(ncheck)=ii+jj*nx
                  endif
               endif
 130           continue
               if (jj .eq. 1) goto 140
!     print*,var(ii,jj-1)
               if ((var(ii,jj-1).ne.mdv).and.                           &
     &              (var(ii,jj-1).ge.value)) then
                  if (checkfl(ii,jj-1) .ne. 1) then
                     ncheck=ncheck+1
                     sobj(nobj)=sobj(nobj)+1
                     checkfl(ii,jj-1)=1
                     iobj(nobj,sobj(nobj))=ii
                     jobj(nobj,sobj(nobj))=jj-1
                     checkind(ncheck)=ii+(jj-2)*nx
                  endif
               endif
 140           continue
               if (ii.eq.nx) goto 150
!     print*,var(ii+1,jj)
               if ((var(ii+1,jj).ne.mdv).and.                           &
     &              (var(ii+1,jj).ge.value)) then
                  if (checkfl(ii+1,jj) .ne. 1) then
                     ncheck=ncheck+1
                     sobj(nobj)=sobj(nobj)+1
                     checkfl(ii+1,jj)=1
                     iobj(nobj,sobj(nobj))=ii+1
                     jobj(nobj,sobj(nobj))=jj
                     checkind(ncheck)=ii+1+(jj-1)*nx
                  endif
               endif
 150           continue
               if (ii .eq. 1) goto 160
!     print*,var(ii-1,jj)
               if ((var(ii-1,jj).ne.mdv).and.                           &
     &              (var(ii-1,jj).ge.value)) then
                  if (checkfl(ii-1,jj) .ne. 1) then
                     ncheck=ncheck+1
                     sobj(nobj)=sobj(nobj)+1
                     checkfl(ii-1,jj)=1
                     iobj(nobj,sobj(nobj))=ii-1
                     jobj(nobj,sobj(nobj))=jj
                     checkind(ncheck)=ii-1+(jj-1)*nx
                  endif
               endif
 160           continue

               do iin=in,ncheck-1
                  checkind(iin)=checkind(iin+1)
               enddo
               ncheck=ncheck-1

               if (ncheck .eq. 0) then
                  goto 250
               else
                  goto 120
               endif
            enddo

 250        continue
            if ( nobj .gt. 0 ) then
               if (sobj(nobj) .ge. maxgp) then
                  print*,sobj(nobj)
                  stop '*** maxgp in sal.f zu klein ***'
               endif
            endif
         enddo
      enddo

      return
      end subroutine objects_common
