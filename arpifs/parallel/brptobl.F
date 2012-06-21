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
!               all processors within a B-set. (and NPROCA broadcasts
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
!     ------------------------------------------------------------------



      USE YOMCT0   , ONLY : NPROCB
      USE YOMMP    , ONLY : NPRCIDS  ,MYSETB   ,MYSENDB  ,MYRECVB  ,NPSP
      USE YOMTAG   , ONLY : MTAGLM
      USE YOMMPI   , ONLY : MREALT
      USE YOMMPAUX , ONLY : TIMCOM


      IMPLICIT LOGICAL (L)

      REAL,INTENT(INOUT) :: PPSP (:)

! === END OF INTERFACE BLOCK ===

      INTERFACE
#include "user_clock.h"
      END INTERFACE

!     ------------------------------------------------------------------

      CALL USER_CLOCK(PELAPSED_TIME=ZCLOCK)

!  The tag value used here is between MTAGLM and MTAGML (see sutag)

      ITAGBR=MTAGLM + 1000

!   The processor "owner" of spsp sends it to others in its B-set

      IF(NPSP.EQ.1) THEN

        DO JROCB=1,NPROCB-1

!*   Send directly the SPSP array

          ISEND=MYSENDB(JROCB)

          CALL MPE_SEND(PPSP,KLEN,MREALT,NPRCIDS(ISEND),
     &     ITAGBR,0,0,0,IERR)
          IF (IERR.LT.0) CALL ABOR1(' BRPTOB : ERROR IN MPE_SEND')

        ENDDO

      ELSE

!   when NPSP .eq. 0 the processor does NOT have the pressure field

!   The pressure field is in the "highest" (having mysetb=nprocb)
!   processor in the "B-set"  (see sudim)

        IRECV=MAXVAL(MYRECVB)
        ILRECV=0

        CALL MPE_RECV(PPSP,KLEN,MREALT,NPRCIDS(IRECV),
     &   ITAGBR,0,0,0,ILRECV,IRECVD,ITAGR,IERR)
        IF (IERR.LT.0) CALL ABOR1(' BRPTOB : ERROR IN MPE_RECV')

        IF (ILRECV.NE.KLEN) THEN
          WRITE(6,*) MYSETB,'receiving',ILRECV,'expected',KLEN
          CALL ABOR1('BRPTOB: RECEIVED MESSAGE NOT CORRECT LENGTH')
        ENDIF

      ENDIF

      CALL USER_CLOCK(PELAPSED_TIME=ZCLOCK2)
      TIMCOM(7)=TIMCOM(7)+ZCLOCK2-ZCLOCK

      RETURN
      END SUBROUTINE BRPTOBL


