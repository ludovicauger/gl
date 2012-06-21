      SUBROUTINE GATHERT(PSPXTG)

!***** *gathert*  ****  gather diffused temperature values

!     Purpose.
!     --------
!               For the Horizontal Diffusion computations, the 
!               diffused temperature values are needed for all levels
!               for all the wave numbers within a A-set. This routine
!               builds up the diffused temperature fields with all
!               levels on each PE. The communication is simplified
!               because all PE's within an A-set has NUMP waves.

!**   Interface.
!     ----------
!        *call* *GATHERT(PSPXTG)

!        Explicit arguments : PSPXTG - Global diff. temperature field
!        --------------------    ( all levels but local spectral waves)

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        MPE_SEND, MPE_RECV  - Communication interface

!     Reference.
!     ----------


!     Author.
!     -------
!        L. Isaksen  *ECMWF*

!     Modifications.
!     --------------
!        Original   : 96-02-02 
!     ------------------------------------------------------------------



      USE YOMDIM   , ONLY : NFLEVG   ,NSMAX    ,NUMP
      USE YOMCT0   , ONLY : NPROCB
      USE YOMMP    , ONLY : NPRCIDS  ,MYSETB   ,NPTRLL   ,MYSENDB  ,
     &            MYRECVB  ,MYRECVSETB
      USE YOMTAG   , ONLY : MTAGBRPR
      USE YOMMPI   , ONLY : MREALT
      USE YOMMPAUX , ONLY : TIMCOM

      IMPLICIT LOGICAL (L)

      INTERFACE
#include "user_clock.h"
      END INTERFACE

      REAL,INTENT(INOUT) :: PSPXTG(NFLEVG,0:NSMAX,2,NUMP)

      REAL ZCOMBUF(NFLEVG*(NSMAX-1)*2*NUMP)
!     ------------------------------------------------------------------

      IBUFLEN=SIZE(ZCOMBUF)

      CALL USER_CLOCK(PELAPSED_TIME=ZCLOCK)
      DO JROCB=1,NPROCB-1

!*      Send local part of diffused temperature array. Because PE's
!       belong to the same A-set they all have NUMP wave numbers

        ISEND=MYSENDB(JROCB)

        IFRSTLEV=NPTRLL(MYSETB)
        ILASTLEV=NPTRLL(MYSETB+1)-1
        ISENDSIZE=(ILASTLEV-IFRSTLEV+1)*(NSMAX+1)*2*NUMP
        CALL MPE_SEND(PSPXTG(IFRSTLEV:ILASTLEV,:,:,:),ISENDSIZE,MREALT,
     &                NPRCIDS(ISEND),MTAGBRPR+2,0,0,0,IERR)
        IF (IERR.LT.0) CALL ABOR1(' GATHERT : ERROR IN MPE_SEND')

        ILRECV = 0
        IRECV  = MYRECVB(JROCB)
        IRECVSET = MYRECVSETB(JROCB)

        CALL MPE_RECV(ZCOMBUF,IBUFLEN,MREALT,NPRCIDS(IRECV),
     &                MTAGBRPR+2,0,0,0,ILRECV,IRECVID,ITAGR,IERR)
        IF (IERR.LT.0) CALL ABOR1(' GATHERT : ERROR IN MPE_RECV')

        IFRSTLEV=NPTRLL(IRECVSET)
        ILASTLEV=NPTRLL(IRECVSET+1)-1

        ILEVELS=ILASTLEV-IFRSTLEV+1
        IEXPECT=ILEVELS*(NSMAX+1)*2*NUMP

        IF (ILRECV.NE.IEXPECT) THEN
          WRITE(6,*) MYSETB,'receiving',ILRECV,'expected',IEXPECT
          CALL ABOR1('GATHERT: RECEIVED MESSAGE NOT CORRECT LENGTH')
        ENDIF

        PSPXTG(IFRSTLEV:ILASTLEV,:,:,:)=RESHAPE(ZCOMBUF,(/ILEVELS,
     &   NSMAX+1,2,NUMP/))

      ENDDO

      CALL USER_CLOCK(PELAPSED_TIME=ZCLOCK2)
      TIMCOM(7)=TIMCOM(7)+ZCLOCK2-ZCLOCK

      RETURN
      END SUBROUTINE GATHERT
