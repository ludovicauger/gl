SUBROUTINE GATHERCOST2(PFSPALT,PFSPSUR,PSPALTG,PSPSURG)

!**** *GATHERCOST2*  - Gather partitioned spectral cost function contributions

!     Purpose.
!     --------
!           Build up global spectral cost function arrays.
!           The global versions will be available on all PE's.
!           This is done in a reproducible manner.

!**   Interface.
!     ----------
!        *CALL* *GATHERCOST2(PFSPALT,PFSPSUR,PSPALTG,PSPSURG)

!        Explicit arguments :
!        --------------------
!        PFSPALT(NFLEVL,:,NUMP)       : Local part of ALT cost function
!        PFSPSUR(NFD2D,NUMP)          : Local part of SUR cost function
!        PSPALTG(NFLEVG,:,0:NVARMAX)  : Global version of cost function
!        PSPSURG(NFD2D,0:NVARMAX)     : Global version of cost function

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        MPL_SEND, MPL_RECV  -  Communication interface

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Lars Isaksen *ECMWF*

!     Modifications.
!     --------------
!        Original   : 96-04-04
!        L. Isaksen : 96-07-07
!        C. Fischer : 99-06-21 nvarmax for global cost function (aladin)
!        G. Mozdzynski : 00-08-09 support use by dfi
!        D.Dent     : 00-09-01  MPE to MPL conversion
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,NF3D     ,NS3D     ,NFD2D    ,&
            &NVARMAX  ,NUMP
USE YOMCT0   , ONLY : NPROC
USE YOMLAP   , ONLY : MYMS
USE YOMLUN   , ONLY : NULOUT
USE YOMMP    , ONLY : NPRCIDS  ,NCOSTLAG ,NUMPP    ,NPTRMS   ,&
            &NALLMS   ,NUMLL    ,NPTRLL   ,MYLEVS   ,MYSENDG  ,&
            &MYRECVG  ,MYSETV   ,NBSETSP
USE YOMMPI   , ONLY : MREALT
USE YOMTAG   , ONLY : MTAGCOST
USE MPL_MODULE


IMPLICIT NONE

REAL_B,INTENT(IN)  :: PFSPALT(:,:,:)
REAL_B,INTENT(IN)  :: PFSPSUR(:,:)
REAL_B,INTENT(OUT) :: PSPALTG(:,:,:)
REAL_B,INTENT(OUT) :: PSPSURG(:,:)

! === END OF INTERFACE BLOCK ===
REAL_B,ALLOCATABLE :: ZCOMSEND(:)
REAL_B,ALLOCATABLE :: ZCOMRECV(:)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IA, IB, IERR, II, ILEV, ILREC, IM, IRECV,&
             &IRECVID, IRECVLEN, IRECVLEV, IRECVNUMP, IRECVSETA, &
             &IRECVSETB, ISEND, ISENDLEN, ITAG, &
             &JFLD, JLEV, JMLOC, JROC ,I3D

!     ------------------------------------------------------------------

I3D=SIZE(PSPALTG,2)
IF( I3D /= NF3D .AND. I3D /= NS3D )THEN
  CALL ABOR1('GATHERCOST2: NUMBER OF 3D VARIABLES WRONG')
ENDIF
ISENDLEN=NFLEVL*I3D*NUMP+NFD2D*NUMP
IRECVLEN=NFLEVG*I3D*(NVARMAX+1)+NFD2D*(NVARMAX+1)
ALLOCATE(ZCOMSEND(ISENDLEN))
ALLOCATE(ZCOMRECV(IRECVLEN))

!     1.    Store this PE's cost function contributions in global array
!           ----------------------------------------------------------

II=0
DO JMLOC=1,NUMP
  IM=MYMS(JMLOC)
  DO JFLD=1,I3D
    DO JLEV=1,NFLEVL
      ILEV=MYLEVS(JLEV)
      PSPALTG(ILEV,JFLD,IM+1)=PFSPALT(JLEV,JFLD,JMLOC)
      II=II+1
      ZCOMSEND(II)=PFSPALT(JLEV,JFLD,JMLOC)
    ENDDO
  ENDDO
  IF( MYSETV  ==  NBSETSP )THEN
    DO JFLD=1,NFD2D
      PSPSURG(JFLD,IM+1)=PFSPSUR(JFLD,JMLOC)
      II=II+1
      ZCOMSEND(II)=PFSPSUR(JFLD,JMLOC)
    ENDDO
  ENDIF
ENDDO

!     2.    Send local spectral arrays to all other PEs
!           -------------------------------------------

ITAG=MTAGCOST+2
DO JROC=1,NPROC-1+NCOSTLAG

  IF (JROC < NPROC) THEN
    ISEND=MYSENDG(JROC)
    CALL MPL_SEND(ZCOMSEND(1:ISENDLEN),KDEST=NPRCIDS(ISEND),KTAG=ITAG, &
             &   CDSTRING='GATHERCOST2:')
  ENDIF

  IF (JROC > NCOSTLAG) THEN
    IRECV=MYRECVG(JROC)
    CALL MPL_RECV(ZCOMRECV(1:IRECVLEN),KSOURCE=NPRCIDS(IRECV),KTAG=ITAG, &
     & KOUNT=ILREC,KFROM=IRECVID,CDSTRING='GATHERCOST2:')
    CALL PE2SET(IRECVID,IA,IB,IRECVSETA,IRECVSETB)
    IRECVNUMP=NUMPP(IRECVSETA)
    IRECVLEV=NUMLL(IRECVSETB)
    IF (ILREC /= IRECVLEV*I3D*IRECVNUMP+NFD2D*IRECVNUMP)&
     &CALL ABOR1('GATHERCOST2: RECEIVED MESSAGE HAS WRONG LENGTH')

!  Extract received message and place it in the global arrays

    II=0
    DO JMLOC=1,IRECVNUMP
      IM=NALLMS(NPTRMS(IRECVSETA)-1+JMLOC)
      DO JFLD=1,I3D
        DO JLEV=1,IRECVLEV
          ILEV=NPTRLL(IRECVSETB)-1+JLEV
          II=II+1
          PSPALTG(ILEV,JFLD,IM+1)=ZCOMRECV(II)
        ENDDO
      ENDDO
      IF( IRECVSETB == NBSETSP )THEN
        DO JFLD=1,NFD2D
          II=II+1
          PSPSURG(JFLD,IM+1)=ZCOMRECV(II)
        ENDDO
      ENDIF
    ENDDO

  ENDIF
ENDDO

DEALLOCATE(ZCOMSEND)
DEALLOCATE(ZCOMRECV)

RETURN
END SUBROUTINE GATHERCOST2
