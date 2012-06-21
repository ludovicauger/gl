SUBROUTINE PE2SET(KPE,KPRGPNS,KPRGPEW,KPRTRW,KPRTRV)

#ifdef DOC

!**** *PE2SET* - Convert from PE number to set numbers

!     Purpose.
!     --------
!        Convert from PE number to set numbers in both
!                  grid-point space and spectral space

!**   Interface.
!     ----------
!        *CALL* *PE2SET(KPE,KPRGPNS,KPRGPEW,KPRTRW,KPRTRV)

!        Explicit arguments :  
!        --------------------
!                  input:   KPE     - integer processor number 
!                                     in the range 1 .. NPROC
!                  output:  KPRGPNS - integer A set number in grid space
!                                     in the range 1 .. NPRGPNS
!                           KPRGPEW - integer B set number in grid space
!                                     in the range 1 .. NPRGPEW
!                           KPRTRW  - integer A set number in spectral space
!                                     in the range 1 .. NPRTRW 
!                           KPRTRV  - integer B set number in spectral space
!                                     in the range 1 .. NPRTRV 

!        Implicit arguments :  YOMMP parameters
!                              NPRGPNS,NPRGPEW,NPRTRW,NPRTRV,NPROC

!        --------------------
!     Method.
!     -------

!        PE allocation order is row oriented (e.g. NPRGPNS or NPRTRW = 4):

!                1  2  3  4 
!                5  6  7  8 
!                9 10 11 12 
!               13 14 15 16 
!                .  .  .  .

!     Externals.
!     ----------
!         NONE

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        David Dent *ECMWF*

!     Modifications.
!     --------------
!        Original : 98-08-19
!        Revision : 98-10-13 row ordering
!        Y.Tremolet: 02-03-13 use groups
!        R. El Khatib : 03-01-23 Case LMPOFF
!     ------------------------------------------------------------------
#endif

#include "tsmbkind.h"

USE YOMCT0   , ONLY : NPRGPNS  ,NPRGPEW  ,NPRTRW   ,NPRTRV   ,NPROC    ,LMPOFF
USE YOMLUN   , ONLY : NULERR
USE MPL_MODULE

IMPLICIT NONE
INTEGER_M,INTENT(IN)  :: KPE
INTEGER_M,INTENT(OUT) :: KPRGPNS,KPRGPEW,KPRTRW,KPRTRV
INTEGER_M :: IPRTRW,IPRTRV

!     ------------------------------------------------------------------

!*       1.    Check input argument for validity 
!              ---------------------------------

IF(KPE <= 0.OR.KPE > NPROC) THEN

  WRITE(*,'(A,2I8)') ' PE2SET INVALID ARGUMENT ',KPE,NPROC
  CALL ABOR1(' PE2SET INVALID ARGUMENT ')

ELSE

!*       2.    Compute output parameters
!              -------------------------

  KPRGPEW=MOD(KPE-1,NPRGPEW)+1
  KPRGPNS=(KPE-1)/NPRGPEW+1

  SELECT CASE (LMPOFF)
    CASE (.TRUE.)
      KPRTRW=(KPE-1)/NPRTRV+1
      KPRTRV=MOD(KPE-1,NPRTRV)+1
    CASE (.FALSE.)
      CALL MPL_CART_COORDS(KPE,KPRTRW,KPRTRV)

!     Just checking for now...
      IPRTRV =MOD(KPE-1,NPRTRV)+1
      IPRTRW =(KPE-1)/NPRTRV+1
      IF (IPRTRV/=KPRTRV .OR. IPRTRW/=KPRTRW) THEN
        write(nulerr,*)'PE2SET IPRTRV,KPRTRV,IPRTRW,KPRTRW=', &
                             & IPRTRV,KPRTRV,IPRTRW,KPRTRW
        CALL ABOR1('PE2SET wrong group values')
      ENDIF
  END SELECT

ENDIF

RETURN
END SUBROUTINE PE2SET
