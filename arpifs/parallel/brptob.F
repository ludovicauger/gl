      SUBROUTINE BRPTOB(PPSP,PSPT,PSPTALLG)

!***** *BRPTOB*  ****  BRoadcast Pressure TO Bset of processors

!     Purpose.
!     --------
!               For the adjoint Horizontal Diffusion computations, the 
!               pressure at ground level is needed on all processors.
!               However, after the trgtol transpose only the  processors
!               with NPSP.eq.1 have this 2D field in their own memory.
!               Temperatures for all NFLEVG levels are also required on
!               all PE's. Both pressure and temperature fields are only
!               required for the local spectral coefficients (NSPEC2). 


!**   Interface.
!     ----------
!        *CALL* *BRPTOB(PPSP,PSPT,PSPTALLG)

!        Explicit arguments : PPSP - distributed surface pressure
!        -------------------- PSPT - distributed temperature
!                             PSPTALLG - temperatures for NFLEVG levels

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
!        MPP Group *METEO FRANCE*

!     Modifications.
!     --------------
!        Original   : 96-10-10 
!        L. Isaksen : 96-12-12  Temperature field added
!     ------------------------------------------------------------------



      USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,NSPEC2
      USE YOMCT0   , ONLY : NPROCA   ,NPROCB
      USE YOMMP    , ONLY : NPRCIDS  ,MYSETB   ,NPTRLL   ,MYSENDB  ,
     &            MYRECVB  ,NPSP
      USE YOMTAG   , ONLY : MTAGBRPR
      USE YOMMPI   , ONLY : MREALT
      USE YOMMPAUX , ONLY : TIMCOM

      IMPLICIT LOGICAL (L)

      REAL,INTENT(INOUT) :: PPSP (:)
      REAL,INTENT(IN)    :: PSPT  (:,:)
      REAL,INTENT(OUT)   :: PSPTALLG(:,:)

! === END OF INTERFACE BLOCK ===

      INTERFACE
#include "user_clock.h"
      END INTERFACE


      REAL ZCOMBUF(NFLEVG,NSPEC2)
!     ------------------------------------------------------------------

      CALL USER_CLOCK(PELAPSED_TIME=ZCLOCK)


!   The PE that owns spsp sends it to other PE's in its B-set

      IF(NPSP.EQ.1) THEN

        DO JROCB=1,NPROCB-1

!*   Send directly the SPSP array

          ISEND=MYSENDB(JROCB)

          CALL MPE_SEND(PPSP,NSPEC2,MREALT,NPRCIDS(ISEND),
     &                  MTAGBRPR,0,0,0,IERR)
          IF (IERR.LT.0) CALL ABOR1(' BRPTOB : ERROR IN MPE_SEND')

        ENDDO

      ELSE

!   when NPSP .eq. 0 the processor does NOT have the pressure field

!   The pressure field is in the "highest" (having mysetb=nprocb)
!   processor in the "B-set"  (see sudim)

        IRECV=MAXVAL(MYRECVB)
        ILRECV=0

        CALL MPE_RECV(PPSP,NSPEC2,MREALT,NPRCIDS(IRECV),
     &                MTAGBRPR,0,0,0,ILRECV,IRECVID,ITAGR,IERR)
        IF (IERR.LT.0) CALL ABOR1(' BRPTOB : ERROR IN MPE_RECV')

        IF (ILRECV.NE.NSPEC2) THEN
          WRITE(6,*) MYSETB,'receiving',ILRECV,'expected',NSPEC2
          CALL ABOR1('BRPTOB: RECEIVED MESSAGE NOT CORRECT LENGTH')
        ENDIF

      ENDIF


!     The temperature field dimensioned NFLEVG*NSPEC2 is build up
!     from the local temperature fields SPT(NFLSUR,NSPEC2). They
!     are distributed among processors in a B-set.

      IBUFLEN=NFLEVG*NSPEC2

      DO JROCB=1,NPROCB-1

!*      Send SPT to other members of the B-set

        ISEND=MYSENDB(JROCB)

        IMSGLEN=NFLEVL*NSPEC2
        CALL MPE_SEND(PSPT(1:NFLEVL,:),IMSGLEN,MREALT,NPRCIDS(ISEND),
     &                MTAGBRPR+1,0,0,0,IERR)
        IF (IERR.LT.0) CALL ABOR1(' BRPTOB : ERROR IN MPE_SEND')

        IRECV=MYRECVB(JROCB)
        ILRECV=0

        CALL MPE_RECV(ZCOMBUF,IBUFLEN,MREALT,NPRCIDS(IRECV),
     &                MTAGBRPR+1,0,0,0,ILRECV,IRECVID,ITAGR,IERR)
        IF (IERR.LT.0) CALL ABOR1(' BRPTOB : ERROR IN MPE_RECV')

!       Determine level range based on id of receiver (IRECVID)

        IBSET=(IRECVID-1)/NPROCA+1
        IFRSTLEV=NPTRLL(IBSET)
        ILASTLEV=NPTRLL(IBSET+1)-1

        ILEVELS=ILASTLEV-IFRSTLEV+1
        IF (ILRECV.NE.ILEVELS*NSPEC2) THEN
          WRITE(6,*) MYSETB,'receiving',ILRECV,'expected',ILEVELS*NSPEC2
          CALL ABOR1('BRPTOB: RECEIVED MESSAGE NOT CORRECT LENGTH')
        ENDIF

!       Store received contribution in the right part of PSPTALLG       

        PSPTALLG(IFRSTLEV:ILASTLEV,:)=RESHAPE(ZCOMBUF,(/ILEVELS,NSPEC2/)
     &   )
      ENDDO

!     Copy local contribution into PSPTALLG

      IFRSTLEV=NPTRLL(MYSETB)
      ILASTLEV=NPTRLL(MYSETB+1)-1
      PSPTALLG(IFRSTLEV:ILASTLEV,:)=PSPT(1:NFLEVL,:)

      CALL USER_CLOCK(PELAPSED_TIME=ZCLOCK2)
      TIMCOM(7)=TIMCOM(7)+ZCLOCK2-ZCLOCK

      RETURN
      END SUBROUTINE BRPTOB
