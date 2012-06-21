SUBROUTINE BRPTOB(PPSP,PSPT,PSPTALLG,LTEMP)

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
!        MPL_SEND, MPL_RECV  - communication interface

!     Reference.
!     ----------


!     Author.
!     -------
!        MPP Group *METEO FRANCE*

!     Modifications.
!     --------------
!        Original   : 96-10-10 
!        L. Isaksen : 96-12-12  Temperature field added
!        M.Hamrud   : 00-02-02  Removal of MYSENDV etc.
!        D.Dent     : 00-09-01  MPE to MPL conversion
!     ------------------------------------------------------------------



#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,NSPEC2
USE YOMCT0   , ONLY : NPRTRV
USE YOMMP    , ONLY : NPRCIDS  ,MYSETV   ,NPTRLL   ,NPSP, MYSETW
USE YOMTAG   , ONLY : MTAGBRPR
USE YOMMPI   , ONLY : MREALT
USE YOMLUN   , ONLY : NULOUT
USE MPL_MODULE


IMPLICIT NONE


REAL_B,INTENT(INOUT) :: PPSP (:)
REAL_B,INTENT(IN)    :: PSPT  (:,:)
REAL_B,INTENT(OUT)   :: PSPTALLG(:,:)
LOGICAL,INTENT(IN),OPTIONAL    :: LTEMP




! === END OF INTERFACE BLOCK ===
REAL_B :: ZCOMBUF(NFLEVG,NSPEC2)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IA, IB, IBSET, IBUFLEN, IERR, IFRSTLEV, ILASTLEV,&
             &ILEVELS, ILRECV, IMSGLEN, IRECV, IRECVID, &
             &ISEND, ITAGR, IW, JROCB,ISENDSET,IRECVSET

!    INTEGER FUNCTIONS
INTEGER_M :: MYSENDSET,MYRECVSET
INTEGER_M :: IREQ
!     ------------------------------------------------------------------

CALL GSTATS(602,0)


!   The PE that owns spsp sends it to other PE's in its B-set

IF(NPSP == 1) THEN

  DO JROCB=1,NPRTRV-1

!*   Send directly the SPSP array

    ISENDSET=MYSENDSET(NPRTRV,MYSETV,JROCB)
    CALL SET2PE(ISEND,0,0,MYSETW,ISENDSET)

    CALL MPL_SEND(PPSP(1:NSPEC2),KDEST=NPRCIDS(ISEND),KTAG=MTAGBRPR, &
             & KMP_TYPE=JP_BLOCKING_STANDARD, &
             &   CDSTRING='BRPTOB:')

  ENDDO

ELSE

!   when NPSP .eq. 0 the processor does NOT have the pressure field

!   The pressure field is in the "highest" (having mysetv=NPRTRV)
!   processor in the "B-set"  (see sudim)

  IRECVSET=NPRTRV
  CALL SET2PE(IRECV,0,0,MYSETW,IRECVSET)
  ILRECV=0

  CALL MPL_RECV(PPSP(1:NSPEC2),KSOURCE=NPRCIDS(IRECV),KTAG=MTAGBRPR, &
   & KOUNT=ILRECV,CDSTRING='BRPTOB:')

  IF (ILRECV /= NSPEC2) THEN
    WRITE(NULOUT,*) MYSETV,'receiving',ILRECV,'expected',NSPEC2
    CALL ABOR1('BRPTOB: RECEIVED MESSAGE NOT CORRECT LENGTH')
  ENDIF

ENDIF


!     The temperature field dimensioned NFLEVG*NSPEC2 is build up
!     from the local temperature fields SPT(NFLSUR,NSPEC2). They
!     are distributed among processors in a B-set.


IBUFLEN=NFLEVG*NSPEC2
  
DO JROCB=1,NPRTRV-1
  
!*      Send SPT to other members of the B-set
  
  ISENDSET=MYSENDSET(NPRTRV,MYSETV,JROCB)
  CALL SET2PE(ISEND,0,0,MYSETW,ISENDSET)
  
  IMSGLEN=NFLEVL*NSPEC2
  CALL MPL_SEND(PSPT(1:NFLEVL,1:NSPEC2),KDEST=NPRCIDS(ISEND),KTAG=MTAGBRPR, &
           & KMP_TYPE=JP_NON_BLOCKING_STANDARD,KREQUEST=IREQ, &
           &   CDSTRING='BRPTOB:')
  
  IRECVSET=MYRECVSET(NPRTRV,MYSETV,JROCB)
  CALL SET2PE(IRECV,0,0,MYSETW,IRECVSET)
  ILRECV=0
  
  CALL MPL_RECV(ZCOMBUF(1:IBUFLEN,1),KSOURCE=NPRCIDS(IRECV),KTAG=MTAGBRPR, &
   & KOUNT=ILRECV,CDSTRING='BRPTOB:')
  CALL MPL_WAIT(ZCOMBUF(1:IBUFLEN,1),KREQUEST=IREQ, &
   & CDSTRING='BRPTOB: ERROR IN MPL_WAIT FOR SENDS')
  
!       Determine level range based on id of receiver (IRECVID)
  
  IRECVID=NPRCIDS(IRECV)
  CALL PE2SET(IRECVID,IA,IB,IW,IBSET)
  IFRSTLEV=NPTRLL(IBSET)
  ILASTLEV=NPTRLL(IBSET+1)-1
  
  ILEVELS=ILASTLEV-IFRSTLEV+1
  IF (ILRECV /= ILEVELS*NSPEC2) THEN
    WRITE(NULOUT,*) MYSETV,'receiving',ILRECV,'expected',ILEVELS*NSPEC2
    CALL ABOR1('BRPTOB: RECEIVED MESSAGE NOT CORRECT LENGTH')
  ENDIF
  
!       Store received contribution in the right part of PSPTALLG       
  
  PSPTALLG(IFRSTLEV:ILASTLEV,:)=RESHAPE(ZCOMBUF,(/ILEVELS,NSPEC2/))
ENDDO
  
!     Copy local contribution into PSPTALLG
  
IFRSTLEV=NPTRLL(MYSETV)
ILASTLEV=NPTRLL(MYSETV+1)-1
PSPTALLG(IFRSTLEV:ILASTLEV,:)=PSPT(1:NFLEVL,:)

CALL GSTATS(602,1)

RETURN
END SUBROUTINE BRPTOB
