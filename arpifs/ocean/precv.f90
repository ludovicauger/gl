      SUBROUTINE precv (cdpname, kiter) 
!****
!               *****************************
!               * OASIS ROUTINE  -  LEVEL C *
!               * -------------     ------- *
!               *****************************

!**** *precv*  - Receive message thru pipes

!     Purpose:
!     -------
!     Receive message on pipe cdpname at iteration kiter

!**   Interface:
!     ---------
!       *CALL*  *precv (cdpname, kiter)*

!     Input:
!     -----
!                cdpname : pipe alias filename (char string)
!                kiter   : coupler iteration number (integer)          

!     Output:
!     ------
!                None

!     Workspace:
!     ---------
!     None

!     Externals:
!     ---------


!     Reference:
!     ---------
!     See OASIS manual (1995)

!     History:
!     -------
!       Version   Programmer     Date      Description
!       -------   ----------     ----      -----------  
!       2.0       L. Terray      95/09/01  created

! %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

!* ---------------------------- Argument declarations -------------------

      CHARACTER*8 cdpname

! %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

!*    1. Receive message
!        ---------------

      READ (cdpname,*) iter

!*    4. End of routine
!        --------------
      RETURN
      END SUBROUTINE precv


