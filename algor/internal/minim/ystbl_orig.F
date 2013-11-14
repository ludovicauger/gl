      subroutine ystbl_orig (store,ybar,sbar,n,j)
!----
!
!     This subroutine should store (if store = .true.) or restore
!     (if store = .false.) a pair (ybar,sbar) at or from position
!     j in memory. Be sure to have 1 <= j <= m, where m in the number
!     of updates specified by subroutine mupdts.
!
!     The subroutine is used only when the (y,s) pairs are not
!     stored in core memory in the arrays ybar(.,.) and sbar(.,.).
!     In this case, the subroutine has to be written by the user.
!
!----
!
!         arguments
!
      IMPLICIT NONE
      logical store
      integer n,j
      real ybar(n),sbar(n)
!
!RJ: does not feel right
      CALL ABOR1("where I in ystblr_orig? zRJ") !RJ-debug
      return
      endsubroutine ystbl_orig
