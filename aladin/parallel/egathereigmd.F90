SUBROUTINE EGATHEREIGMD(PFGEGVNS,PFGEDVNS,PFGEGVND,PFGEDVND,&
 & PFGEGVNQ,PFGEDVNQ,PFGEGVNU,PFGEDVNU)  

!**** *EGATHEREIGMD*  - Gather partitioned eigenvectors to global form

!     Purpose.
!     --------
!           Gather global versions of FGExxxx on each PE. Global
!           versions are required to perform Jb calculations.

!**   Interface.
!     ----------
!        *CALL* *EGATHEREIGMD(...)

!        Explicit arguments :
!        --------------------
!        PFGExxxx        : Local Eigenvector arrays  (input)

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        MPL_SEND, MPL_RECV  -  communication interface

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Claude Fischer *Meteo-France*

!     Modifications.
!     --------------
!        Original  : 99-06-10
!        C. Fischer: 00-04-11 Removal of mysenda etc...
!        C. Fischer: 01-03-16 new mpl message passing
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NSMAX
USE YOMCT0   , ONLY : NPRTRW
USE YOMMP    , ONLY : NPRCIDS  ,MYSETV  ,MYSETW
USE YOMTAG   , ONLY : MTAGEIGMD
USE YOMJG    , ONLY : FGEDVNS  ,FGEGVNS  ,FGEDVNU  ,FGEGVNU  ,&
 & FGEDVND  ,FGEGVND  ,FGEDVNQ  ,FGEGVNQ  
USE YEMMP    , ONLY : NUEMP    ,MYENS    ,NUEMPP   ,NEALLNS  ,&
 & NEPTRNS  
USE MPL_MODULE

IMPLICIT NONE

REAL(KIND=JPRB)   ,INTENT(IN)    :: PFGEGVNS(:,:) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PFGEDVNS(:,:,:) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PFGEGVND(:,:) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PFGEDVND(:,:,:) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PFGEGVNQ(:,:) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PFGEDVNQ(:,:,:) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PFGEGVNU(:,:) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PFGEDVNU(:,:,:) 
! === END OF INTERFACE BLOCK ===
REAL(KIND=JPRB),ALLOCATABLE :: ZSENDBUF(:,:), ZRECVBUF(:,:)

INTEGER(KIND=JPIM) :: IA, IB, IBUFLEN, ICOMSIZE, IDIMD, IDIMQ,&
 & IDIMS, IDIMU, IEND1, IEND10, IEND2, IEND3, &
 & IEND4, IEND5, IEND6, IEND7, IEND8, IEND9, ILREC, IN, IRECV, IRECVID, IRECVNUMP, &
 & IRECVSETW, ISEND, ISENDLEN, ISTA, ISTA1, &
 & ISTA10, ISTA2, ISTA3, ISTA4, ISTA5, ISTA6, &
 & ISTA7, ISTA8, ISTA9, ITAG, IV, &
 & J2, JNLOC, JROCA, IRECVSETA, ISENDSETA  

!     INTEGER FUNCTIONS
INTEGER(KIND=JPIM) :: MYSENDSET,MYRECVSET
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "pe2set.intfb.h"
#include "set2pe.intfb.h"

!     ----------------------------------------------------------------------

!     1.    Store local Eigenmodes in global arrays
!           ----------------------------------------

IF (LHOOK) CALL DR_HOOK('EGATHEREIGMD',0,ZHOOK_HANDLE)
DO JNLOC=1,NUEMP
  IN=MYENS(JNLOC)
  FGEGVNS(:,IN)=PFGEGVNS(:,JNLOC)
  FGEGVND(:,IN)=PFGEGVND(:,JNLOC)
  FGEGVNQ(:,IN)=PFGEGVNQ(:,JNLOC)
  FGEGVNU(:,IN)=PFGEGVNU(:,JNLOC)
  FGEDVNS(:,:,IN)=PFGEDVNS(:,:,JNLOC)
  FGEDVND(:,:,IN)=PFGEDVND(:,:,JNLOC)
  FGEDVNQ(:,:,IN)=PFGEDVNQ(:,:,JNLOC)
  FGEDVNU(:,:,IN)=PFGEDVNU(:,:,JNLOC)
ENDDO

!     ------------------------------------------------------------------

!     2.    Fill and send local spectral arrays to all PE's in the A-set
!           ------------------------------------------------------------

IDIMS =SIZE(PFGEGVNS,1)
IDIMD =SIZE(PFGEGVND,1)
IDIMQ =SIZE(PFGEGVNQ,1)
IDIMU =SIZE(PFGEGVNU,1)

ICOMSIZE=IDIMS + IDIMD + IDIMQ + IDIMU +&
 & IDIMS*IDIMS +IDIMD*IDIMD +IDIMQ*IDIMQ +IDIMU*IDIMU  

ISTA1=1
IEND1=ISTA1+IDIMS-1
ISTA2=IEND1+1
IEND2=ISTA2+IDIMD-1
ISTA3=IEND2+1
IEND3=ISTA3+IDIMQ-1
ISTA4=IEND3+1
IEND4=ISTA4+IDIMU-1
ISTA5=IEND4+1
IEND5=ISTA5-1
ISTA6=IEND5+1
IEND6=ISTA6+IDIMS*IDIMS-1
ISTA7=IEND6+1
IEND7=ISTA7+IDIMD*IDIMD-1
ISTA8=IEND7+1
IEND8=ISTA8+IDIMQ*IDIMQ-1
ISTA9=IEND8+1
IEND9=ISTA9+IDIMU*IDIMU-1
ISTA10=IEND9+1
IEND10=ISTA10-1

IF (IEND10 /= ICOMSIZE) CALL ABOR1(&
 & 'EGATHEREIGMD: WRONG DIMENSIONING OF COMMUNICATION BUFFER')  

ALLOCATE (ZSENDBUF(ICOMSIZE,NUEMP))
ISENDLEN=SIZE(ZSENDBUF)

ZSENDBUF(ISTA1:IEND1,:)=PFGEGVNS(:,:)
ZSENDBUF(ISTA2:IEND2,:)=PFGEGVND(:,:)
ZSENDBUF(ISTA3:IEND3,:)=PFGEGVNQ(:,:)
ZSENDBUF(ISTA4:IEND4,:)=PFGEGVNU(:,:)

DO J2=1,IDIMS
  ISTA=ISTA6+(J2-1)*IDIMS
  ZSENDBUF(ISTA:ISTA+IDIMS-1,:)=PFGEDVNS(:,J2,:)
ENDDO
DO J2=1,IDIMD
  ISTA=ISTA7+(J2-1)*IDIMD
  ZSENDBUF(ISTA:ISTA+IDIMD-1,:)=PFGEDVND(:,J2,:)
ENDDO
DO J2=1,IDIMQ
  ISTA=ISTA8+(J2-1)*IDIMQ
  ZSENDBUF(ISTA:ISTA+IDIMQ-1,:)=PFGEDVNQ(:,J2,:)
ENDDO
DO J2=1,IDIMU
  ISTA=ISTA9+(J2-1)*IDIMU
  ZSENDBUF(ISTA:ISTA+IDIMU-1,:)=PFGEDVNU(:,J2,:)
ENDDO

!  Receive buffer over-dimensioned due to laziness

ALLOCATE (ZRECVBUF(ICOMSIZE,NSMAX+1))
IBUFLEN=SIZE(ZRECVBUF)
ITAG=MTAGEIGMD

DO JROCA=1,NPRTRW-1

!  here there is a slight danger because the original arp/ifs code was
!  fitted for successive Fourier space transpositions.
!  however, it is believed that the whole set of communications still
!  acts as a bijection in the space of processors

  ISENDSETA=MYSENDSET(NPRTRW,MYSETW,JROCA)
  CALL SET2PE(ISEND,0,0,ISENDSETA,MYSETV)
  CALL MPL_SEND(ZSENDBUF(1:ISENDLEN,1),KDEST=NPRCIDS(ISEND),KTAG=ITAG,&
   & CDSTRING='EGATHEREIGMD:')  

  IRECVSETA=MYRECVSET(NPRTRW,MYSETW,JROCA)
  CALL SET2PE(IRECV,0,0,IRECVSETA,MYSETV)
  CALL MPL_RECV(ZRECVBUF(1:IBUFLEN,1),KSOURCE=NPRCIDS(IRECV),KTAG=ITAG,&
   & KOUNT=ILREC,KFROM=IRECVID,CDSTRING='EGATHEREIGMD:')  

  CALL PE2SET(IRECVID,IA,IB,IRECVSETW,IV)
  IRECVNUMP=NUEMPP(IRECVSETW)
  IF (IEND10*IRECVNUMP /= ILREC) CALL ABOR1(&
   & 'EGATHEREIGMD: WRONG AMOUNT RECEIVED ')  

!OCL NOVREC
  DO JNLOC=1,IRECVNUMP
    IN=NEALLNS(NEPTRNS(IRECVSETW)-1+JNLOC)
    FGEGVNS (:,IN)=ZRECVBUF(ISTA1:IEND1,JNLOC)
    FGEGVND (:,IN)=ZRECVBUF(ISTA2:IEND2,JNLOC)
    FGEGVNQ (:,IN)=ZRECVBUF(ISTA3:IEND3,JNLOC)
    FGEGVNU (:,IN)=ZRECVBUF(ISTA4:IEND4,JNLOC)

    DO J2=1,IDIMS
      ISTA=ISTA6+(J2-1)*IDIMS
      FGEDVNS(:,J2,IN)=ZRECVBUF(ISTA:ISTA+IDIMS-1,JNLOC)
    ENDDO
    DO J2=1,IDIMD
      ISTA=ISTA7+(J2-1)*IDIMD
      FGEDVND(:,J2,IN)=ZRECVBUF(ISTA:ISTA+IDIMD-1,JNLOC)
    ENDDO
    DO J2=1,IDIMQ
      ISTA=ISTA8+(J2-1)*IDIMQ
      FGEDVNQ(:,J2,IN)=ZRECVBUF(ISTA:ISTA+IDIMQ-1,JNLOC)
    ENDDO
    DO J2=1,IDIMU
      ISTA=ISTA9+(J2-1)*IDIMU
      FGEDVNU(:,J2,IN)=ZRECVBUF(ISTA:ISTA+IDIMU-1,JNLOC)
    ENDDO

  ENDDO
ENDDO

DEALLOCATE (ZSENDBUF, ZRECVBUF)

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('EGATHEREIGMD',1,ZHOOK_HANDLE)
END SUBROUTINE EGATHEREIGMD
