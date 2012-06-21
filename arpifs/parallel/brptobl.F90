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
!        MPE_SEND, MPE_RECV  - communication interface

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
!     ------------------------------------------------------------------



#include "tsmbkind.h"

USE YOMCT0   , ONLY : NPRTRV
USE YOMMP    , ONLY : NPRCIDS  ,MYSETV   ,NPSP, MYSETW
USE YOMTAG   , ONLY : MTAGLM
USE YOMMPI   , ONLY : MREALT



IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KLEN



REAL_B,INTENT(INOUT) :: PPSP (:)

! === END OF INTERFACE BLOCK ===

!     LOCAL INTEGER SCALARS
INTEGER_M :: IERR, ILRECV, IRECV, IRECVD, ISEND, ITAGBR, ITAGR, JROCB
INTEGER_M :: ISENDSET,IRECVSET

!    INTEGER FUNCTIONS
INTEGER_M :: MYSENDSET,MYRECVSET
!
!     ------------------------------------------------------------------


!  The tag value used here is between MTAGLM and MTAGML (see sutag)

ITAGBR=MTAGLM + 1000

!   The processor "owner" of spsp sends it to others in its B-set

IF(NPSP == 1) THEN

  DO JROCB=1,NPRTRV-1

!*   Send directly the SPSP array

    ISENDSET=MYSENDSET(NPRTRV,MYSETV,JROCB)
    CALL SET2PE(ISEND,0,0,MYSETW,ISENDSET)

    CALL MPE_SEND(PPSP,KLEN,MREALT,NPRCIDS(ISEND),ITAGBR,0,0,0,IERR)
    IF (IERR < 0) CALL ABOR1(' BRPTOB : ERROR IN MPE_SEND')

  ENDDO

ELSE

!   when NPSP .eq. 0 the processor does NOT have the pressure field

!   The pressure field is in the "highest" (having mysetv=NPRTRV)
!   processor in the "B-set"  (see sudim)

  IRECVSET=NPRTRV
  CALL SET2PE(IRECV,0,0,MYSETW,IRECVSET)
  ILRECV=0

  CALL MPE_RECV(PPSP,KLEN,MREALT,NPRCIDS(IRECV),&
   &ITAGBR,0,0,0,ILRECV,IRECVD,ITAGR,IERR)
  IF (IERR < 0) CALL ABOR1(' BRPTOB : ERROR IN MPE_RECV')

  IF (ILRECV /= KLEN) THEN
    WRITE(6,*) MYSETV,'receiving',ILRECV,'expected',KLEN
    CALL ABOR1('BRPTOB: RECEIVED MESSAGE NOT CORRECT LENGTH')
  ENDIF

ENDIF


RETURN
END SUBROUTINE BRPTOBL



