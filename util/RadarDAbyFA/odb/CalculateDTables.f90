      subroutine CalculateDobsTables(cobstype)

      use mod_kons, only   : jpim
      use mod_luio, only : nout
      use mod_nml, only : npools, lupsclFA, verboselev
      use mod_mpi, only : mxnrproc, nproc, myproc, ibuf3
      use mod_obs, only : ntrans, ptable_r, ptable_a, ttable_r, ttable_a, nAMDRobs, nRADARobs

      implicit none

      character(len=1), intent(in) :: cobstype

      integer(kind=jpim), dimension(mxnrproc) :: nobs_r, nobs_a 
      integer(kind=jpim), dimension(1) :: iposmx, iposmn
      integer(kind=jpim) :: jtsk, iirdn, i, it, nobs_m, it2

      SELECT CASE (cobstype)

      CASE ('R')

      nobs_r=-1
      ttable_r=-1
      ptable_r=-1

      do iirdn=1,nproc
      jtsk=iirdn-1
      nobs_r(iirdn)=ibuf3(jtsk*9+8)
! sanity check
      if ( myproc == iirdn .and. nobs_r(iirdn) /= nRADARobs ) then
      print*,'CalculateDobsTables: ERROR: nobs_r(iirdn) /= nRADARobs ',nobs_r(iirdn),nRADARobs,' myproc=',myproc
      call flush(nout(myproc))
      CALL abort
      endif
      write(nout(myproc),*) 'CalculateDobsTables: before: radar ',iirdn,' nobs_r= ',nobs_r(iirdn)
      enddo 

! tables for radar data

      nobs_m=sum(nobs_r(1:nproc))/nproc

      if ( nproc == 1 .or. nobs_m == 0 ) return
 
      ONTRANS1 : do it=1,nproc

      iposmx=maxloc(nobs_r(1:nproc))
      iposmn=minloc(nobs_r(1:nproc))

      if ( nobs_r(iposmx(1)) < nobs_m ) then
      print*,'CalculateDobsTables: ERROR: nobs_r(iposmx(1)) < nobs_m ',nobs_r(iposmx(1)),nobs_m,' myproc=',myproc
      call flush(nout(myproc))
      CALL abort
      endif

      if ( (nobs_r(iposmn(1)) > npools/nproc + mod(npools,nproc)) .or. iposmx(1) == iposmn(1) ) then  
      write(nout(myproc),*) 'CalculateDobsTables: RADARobs already balanced myproc=',myproc
      do i=1,nproc
      write(nout(myproc),*) 'CalculateDobsTables: after: radar ',i,' nobs_r= ',nobs_r(i)
      enddo
      do i=1,nproc
      write(nout(myproc),*) 'CalculateDobsTables: trans=',i,' FROM ',ttable_r(1,i),' : ',ptable_r(1,1,i),ptable_r(2,1,i),&
      ' TO ',ttable_r(2,i),' : ',ptable_r(1,2,i),ptable_r(2,2,i)
      enddo
      exit ONTRANS1
      endif

      do it2=1,it-1
! avoid too much shuffling 
      if ( ttable_r(2,it2) == iposmx(1) .or. ttable_r(1,it2) == iposmn(1)  ) then
      write(nout(myproc),*) 'CalculateDobsTables: RADARobs already balanced myproc=',myproc
      do i=1,nproc
      write(nout(myproc),*) 'CalculateDobsTables: after: radar ',i,' nobs_r= ',nobs_r(i)
      enddo
      do i=1,nproc
      write(nout(myproc),*) 'CalculateDobsTables: trans=',i,' FROM ',ttable_r(1,i),' : ',ptable_r(1,1,i),ptable_r(2,1,i),&
      ' TO ',ttable_r(2,i),' : ',ptable_r(1,2,i),ptable_r(2,2,i)
      enddo
      exit ONTRANS1
      endif
      enddo

      ttable_r(1,it)=iposmx(1)
      ttable_r(2,it)=iposmn(1)

      ptable_r(2,1,it)=nobs_r(iposmx(1))

      if ( nobs_r(iposmx(1)) - nobs_m  >= nobs_m ) then
      ptable_r(1,1,it)=nobs_r(iposmx(1)) - nobs_m + 1
      else
      ptable_r(1,1,it)=nobs_r(iposmx(1))/2 + 1
      endif

      ptable_r(1,2,it)=nobs_r(iposmn(1)) + 1
      ptable_r(2,2,it)=nobs_r(iposmn(1)) + ptable_r(2,1,it) - ptable_r(1,1,it) + 1

      nobs_r(iposmx(1))=ptable_r(1,1,it)-1
      nobs_r(iposmn(1))=ptable_r(2,2,it)

! debug

      if ( verboselev == 2 ) then
      do i=1,nproc
      write(nout(myproc),*) 'CalculateDobsTables: after it=',it,' : radar ',i,' nobs_r= ',nobs_r(i)
      enddo
      do i=1,nproc
      write(nout(myproc),*) 'CalculateDobsTables: trans=',i,' FROM ',ttable_r(1,i),' : ',ptable_r(1,1,i),ptable_r(2,1,i),&
      ' TO ',ttable_r(2,i),' : ',ptable_r(1,2,i),ptable_r(2,2,i)
      enddo
      call flush(nout(myproc))
      endif
      enddo ONTRANS1

! sanity check. Sets of sending tasks and receiving tasks must be disjoint

      do it=1,ntrans
      if ( ttable_r(1,it) == -1 ) cycle
      do it2=1,ntrans
      if ( ttable_r(1,it) == ttable_r(2,it2) ) then
      print*,'CalculateDobsTables: myproc=',myproc,' wrong ttable_r'
      print*,'CalculateDobsTables: ',ttable_r(1,it),ttable_r(2,it2)
      call flush(nout(myproc))
      CALL abort 
      endif
      enddo
      enddo


      nRADARobs=nobs_r(myproc) 

      write(nout(myproc),*) 'CalculateDobsTables: Final number of RADARobs in this task=',nRADARobs

      CASE ('A')

      nobs_a=-1
      ttable_a=-1
      ptable_a=-1

      if ( .not. lupsclFA ) return

      do iirdn=1,nproc
      jtsk=iirdn-1
      nobs_a(iirdn)=ibuf3(jtsk*9+9)
! sanity check
      if ( myproc == iirdn .and. nobs_a(iirdn) /= nAMDRobs ) then
      print*,'CalculateDobsTables: ERROR: nobs_a(iirdn) /= nAMDRobs ',nobs_a(iirdn),nAMDRobs,' myproc=',myproc
      call flush(nout(myproc))
      CALL abort
      endif
      write(nout(myproc),*) 'CalculateDobsTables: before: radar ',iirdn,' nobs_a= ',nobs_a(iirdn)
      enddo

      nobs_m=sum(nobs_a(1:nproc))/nproc

      if (  nproc == 1 .or. nobs_m == 0 ) return

      ONTRANS2 : do it=1,nproc

      iposmx=maxloc(nobs_a(1:nproc))
      iposmn=minloc(nobs_a(1:nproc))

      if ( nobs_a(iposmx(1)) < nobs_m ) then
      print*,'CalculateDobsTables: ERROR: nobs_a(iposmx(1)) < nobs_m ',nobs_a(iposmx(1)),nobs_m,' myproc=',myproc
      call flush(nout(myproc))
      CALL abort
      endif

      if ( (nobs_a(iposmn(1)) > npools/nproc + mod(npools,nproc)) .or. iposmx(1) == iposmn(1) ) then
      write(nout(myproc),*) 'CalculateDobsTables: pseudoAMDR obs already balanced myproc=',myproc
      do i=1,nproc
      write(nout(myproc),*) 'CalculateDobsTables: after: radar ',i,' nobs_a= ',nobs_a(i)
      enddo
      do i=1,nproc
      write(nout(myproc),*) 'CalculateDobsTables: trans=',i,' FROM ',ttable_a(1,i),' : ',ptable_a(1,1,i),ptable_a(2,1,i),&
      ' TO ',ttable_a(2,i),' : ',ptable_a(1,2,i),ptable_a(2,2,i)
      enddo
      exit ONTRANS2
      endif

      do it2=1,it-1
! avoid second-go re-distribution 
      if ( ttable_a(2,it2) == iposmx(1) .or. ttable_a(1,it2) == iposmn(1) ) then
      write(nout(myproc),*) 'CalculateDobsTables: RADARobs already balanced myproc=',myproc
      do i=1,nproc
      write(nout(myproc),*) 'CalculateDobsTables: after: radar ',i,' nobs_a= ',nobs_a(i)
      enddo
      do i=1,nproc
      write(nout(myproc),*) 'CalculateDobsTables: trans=',i,' FROM ',ttable_a(1,i),' : ',ptable_a(1,1,i),ptable_a(2,1,i),&
      ' TO ',ttable_a(2,i),' : ',ptable_a(1,2,i),ptable_a(2,2,i)
      enddo
      exit ONTRANS2
      endif
      enddo

      ttable_a(1,it)=iposmx(1)
      ttable_a(2,it)=iposmn(1)

      ptable_a(2,1,it)=nobs_a(iposmx(1))

      if ( nobs_a(iposmx(1)) - nobs_m  >= nobs_m ) then
      ptable_a(1,1,it)=nobs_a(iposmx(1)) - nobs_m + 1
      else
      ptable_a(1,1,it)=nobs_a(iposmx(1))/2 + 1
      endif

      ptable_a(1,2,it)=nobs_a(iposmn(1)) + 1
      ptable_a(2,2,it)=nobs_a(iposmn(1)) + ptable_a(2,1,it) - ptable_a(1,1,it) + 1

      nobs_a(iposmx(1))=ptable_a(1,1,it)-1
      nobs_a(iposmn(1))=ptable_a(2,2,it)

      enddo ONTRANS2

      do it=1,ntrans
      if ( ttable_a(1,it) == -1 ) cycle
      do it2=1,ntrans
      if ( ttable_a(1,it) == ttable_a(2,it2) ) then
      print*,'CalculateDobsTables: myproc=',myproc,' wrong ttable_a'
      print*,'CalculateDobsTables: ',ttable_a(1,it),ttable_a(2,it2)
      call flush(nout(myproc))
      CALL abort
      endif
      enddo
      enddo

      nAMDRobs=nobs_a(myproc)

      write(nout(myproc),*) 'CalculateDobsTables: Final number of AMDRobs in this task=',nAMDRobs

      END SELECT

      end subroutine CalculateDobsTables
