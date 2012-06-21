SUBROUTINE BRPTOBL(KLEN,PPSP)

!***** *brptob*  ****  BRoadcast Pressure TO Bset of processors, 
!                    after Legendre transforms for Fourier space
!                   horizontal diffusion

!     Purpose.
!     --------
!               for the Horizontal Diffusion computations, the 
!               pressure at ground level is used in all processors.
!               However, after Legendre transforms only the  processor
!               with NPSP.eq.1 has this 2D field in its memory.
!               We then
!               need to broadcast the pressure field coefficients to
!               all processors within a B-set. (and NPRTRV broadcasts
!               occur simultaneously)

!**   Interface.
!     ----------
!        *call* *brptobl

!        Explicit arguments : PPSP - distributed surface pressure
!        -------------------- 

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        MPL_SEND, MPL_RECV  - communication interface

!     Reference.
!     ----------

!     Author.
!     -------
!        M.Tolstykh after BRPTOB,
!        MPP Group *METEO FRANCE*

!     Modifications.
!     --------------
!        Original   : 96-10-23 
!        M.Hamrud   : 00-02-02  Removal of MYSENDV etc.
!        D.Dent     : 00-09-01  MPE to MPL conversion
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0   , ONLY : NPRTRV
USE YOMMP    , ONLY : NPRCIDS  ,MYSETV   ,NPSP, MYSETW
USE YOMTAG   , ONLY : MTAGLM
USE YOMLUN   , ONLY : NULOUT
USE MPL_MODULE

IMPLICIT NONE

!     DUMMY ARGUMENTS
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEN 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PPSP(KLEN) 
! === END OF INTERFACE BLOCK ===

INTEGER(KIND=JPIM) ::  ILRECV, IRECV, ISEND, ITAGBR, JROCB
INTEGER(KIND=JPIM) :: ISENDSET,IRECVSET

!    INTEGER FUNCTIONS
INTEGER(KIND=JPIM) :: MYSENDSET
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "set2pe.intfb.h"

!     ------------------------------------------------------------------

!  The tag value used here is between MTAGLM and MTAGML (see sutag)

IF (LHOOK) CALL DR_HOOK('BRPTOBL',0,ZHOOK_HANDLE)
ITAGBR=MTAGLM + 1000

!   The processor "owner" of spsp sends it to others in its B-set

IF(NPSP == 1) THEN

  DO JROCB=1,NPRTRV-1

!*   Send directly the SPSP array

    ISENDSET=MYSENDSET(NPRTRV,MYSETV,JROCB)
    CALL SET2PE(ISEND,0,0,MYSETW,ISENDSET)

    CALL MPL_SEND(PPSP(1:KLEN),KDEST=NPRCIDS(ISEND),KTAG=ITAGBR, &
     & CDSTRING='BRPTOBL:')  

  ENDDO

ELSE

!   when NPSP .eq. 0 the processor does NOT have the pressure field

!   The pressure field is in the "highest" (having mysetv=NPRTRV)
!   processor in the "B-set"  (see sudim)

  IRECVSET=NPRTRV
  CALL SET2PE(IRECV,0,0,MYSETW,IRECVSET)
  ILRECV=0

  CALL MPL_RECV(PPSP(1:KLEN),KSOURCE=NPRCIDS(IRECV),KTAG=ITAGBR, &
   & KOUNT=ILRECV,CDSTRING='BRPTOBL:')  

  IF (ILRECV /= KLEN) THEN
    WRITE(NULOUT,*) MYSETV,'receiving',ILRECV,'expected',KLEN
    CALL ABOR1('BRPTOB: RECEIVED MESSAGE NOT CORRECT LENGTH')
  ENDIF

ENDIF

IF (LHOOK) CALL DR_HOOK('BRPTOBL',1,ZHOOK_HANDLE)
END SUBROUTINE BRPTOBL

