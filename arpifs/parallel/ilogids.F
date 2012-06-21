      function ilogids(kid,kproc,kstart,kjump)

!     function which gives the logical processor identification, given
!     it's processor id. (when called with kstart=1 and kjump=1 )
!     Educated choices of kstart and kjump allow to restrict the search
!     to restricted sets.

!    Saulo Barros    -        05/26/94


      USE YOMMP    , ONLY : NPRCIDS

      integer ilogids

      do i=kstart,kproc,kjump
        if (nprcids(i) .eq. kid) then
          ilogids = i
          return
        endif
      ENDDO
      call abor1('error in function ilogids')
      end
