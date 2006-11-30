      subroutine MINIMA(pll,klen,kmin,knmmn)

!       call MINIMA(zdist,iphi,ixMn,nMn)

!     Find likely minima in a log-likelihood array

!     Strategy:
!             Looks for minima in the array pLL(kMin) in a three-point
!             comparison. Points for which pLL >= rBig are rejected.
!             Smooth in case of broad minima.

!     Input:
!             pll:    Array of log-likelihoods
!             klen:   Relevant length of the array pLL

!      Output:
!             kmin:   Array containing the indices of minima
!             knmmn:  Number of minima found

!     Author:
!             Ad Stoffelen  KNMI/ECMWF                        18/4/'95
!               Based on ESA's MINIMA  processing routine


      USE QTABDATA   
      USE QEXTRA

      implicit logical(l)

      real,intent(in)      :: pll(klen)
      integer, intent(in)  :: klen
      integer, intent(out) :: kmin(klen),knmmn

!     Local variables:
!             rllm:   Smoothed log-likelihoods i.c.o. low skill

      real rllm(0:klen+1)

      rllm(1:klen) = pll(1:klen)
      rllm(0)      = pll(klen)
      rllm(klen+1) = pll(1)

      kmin(1:klen) = nmdi

!     2. Find all minima. Store index position in kmin()

      knmmn=0
      do j = 1, klen
        if (rllm(j+1).ge.rllm(j) .and. rllm(j-1).gt.rllm(j)) then
          knmmn = knmmn + 1
          kmin(knmmn) = j
        endif
      enddo

!     3. Sort the minima. Place in start of kmin()

      do j = 1,knmmn-1
        indx = j
        do jc = j + 1, knmmn
          if ( pll(kmin(jc)) .lt. pll(kmin(indx)) ) then
            indx = jc
          endif
        enddo
        iminindx = kmin(indx)
        kmin(indx) = kmin(j)
        kmin(j) = iminindx
      enddo

!     9. Debugging

      if( knmmn.eq.0 )then
        write(*,*) "MINIMA: None : ", knmmn, pll
        stop
      endif

      if( ldebug )then
        if( knmmn.gt.klen/2 .or. knmmn.lt.1 )then
          print*, ' MINIMA: ERROR: Wrong # of minima! '
     +             ,knmmn, klen, pll
          stop 'knmmn wrong'
        endif

        do j = 1,knmmn
          if( kmin(j) .gt. 72 )then
            write(*,*)"MINIMA: Index > 72  -> ",knmmn
            write(*,'(1x,10i5)')(kMin(ipr),ipr=1,knmmn)
            write(*,*) ( pLL( kMin(ipr) ), ipr = 1, knmmn )
            stop 'kmin.gt.72'
          endif
        enddo

        if( knmmn .ge. 10 )then
          write(*,*)"MINIMA: More than 10 -> ",knmmn
     +             , ( pLL( kMin(ipr) ), ipr = 1, knmmn )
          write(*,'(1x,10i5)')(kMin(ipr),ipr=1,knmmn)
        endif
      endif

      end
