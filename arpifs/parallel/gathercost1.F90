SUBROUTINE GATHERCOST1(YDGEOMETRY,KDIM,PJCCOST,PFJCCOSTG)

!**** *GATHERCOST1*  - Gather partitioned spectral cost function contributions

!     Purpose.
!     --------
!           Build up global spectral cost function arrays.
!           This is done in a reproducible manner.

!**   Interface.
!     ----------
!        *CALL* *GATHERCOST1(...)

!        Explicit arguments :
!        --------------------
!        KDIM  ( NF3D+NFD2D or NF3D+NFD2D+NFC2D ) : Dimension
!        PJCCOST(KDIM,NUMP)      : Local contribution to JC
!        PFJCCOSTG(KDIM,0:NVARMAX) : Global version of JC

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
!      Lars Isaksen *ECMWF*
!      Original   : 96-04-04

!     Modifications.
!     --------------
!      Y.Tremolet : 02-08-07 removed Jb
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLAP   , ONLY : YRLAP
USE YOMMP0   , ONLY : NPRTRW, NPRCIDS, MYSETV, MYSETW  
USE YOMTAG   , ONLY : MTAGCOST
USE MPL_MODULE

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)       :: YDGEOMETRY
INTEGER(KIND=JPIM),INTENT(IN)    :: KDIM 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PJCCOST(:,:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PFJCCOSTG(KDIM,0:YDGEOMETRY%YRDIM%NVARMAX) 

INTEGER(KIND=JPIM), EXTERNAL :: MYSENDSET,MYRECVSET
REAL(KIND=JPRB) :: ZCOMSEND(KDIM*YDGEOMETRY%YRDIM%NUMP)
REAL(KIND=JPRB) :: ZCOMRECV(KDIM*(YDGEOMETRY%YRDIM%NVARMAX+1))

INTEGER(KIND=JPIM) :: IBUFRECV, IBUFSEND, ILREC, IM, IRECV,&
 & IRECVNUMP, IRECVSETA, ISENDSETA,ISEND, ITAG,&
 & JMLOC, JROC,J1,II  

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "set2pe.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GATHERCOST1',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NUMP=>YDDIM%NUMP, NVARMAX=>YDDIM%NVARMAX, &
 & MYMS=>YRLAP%MYMS, &
 & NALLMS=>YDMP%NALLMS, NPTRMS=>YDMP%NPTRMS, NUMPP=>YDMP%NUMPP)


IBUFSEND=SIZE(ZCOMSEND)
IBUFRECV=SIZE(ZCOMRECV)

!     1.    Store this PE's cost function contributions in global array
!           -----------------------------------------------------------

DO JMLOC=1,NUMP
  IM=MYMS(JMLOC)
  PFJCCOSTG(:,IM)=PJCCOST(:,JMLOC)
ENDDO

!     2.    Send local spectral arrays to all other PEs
!           -------------------------------------------

ITAG=MTAGCOST
II=0
DO JMLOC=1,NUMP
  DO J1=1,KDIM
    II=II+1
    ZCOMSEND(II)=PJCCOST(J1,JMLOC)
  ENDDO
ENDDO
    
CALL GSTATS_BARRIER(777)
DO JROC=1,NPRTRW-1

  CALL GSTATS(668,0)
  ISENDSETA=MYSENDSET(NPRTRW,MYSETW,JROC)
  CALL SET2PE(ISEND,0,0,ISENDSETA,MYSETV)
  CALL MPL_SEND(ZCOMSEND(1:IBUFSEND),KDEST=NPRCIDS(ISEND),KTAG=ITAG, &
   & CDSTRING='GATHERCOST1:')  

  IRECVSETA=MYRECVSET(NPRTRW,MYSETW,JROC)
  CALL SET2PE(IRECV,0,0,IRECVSETA,MYSETV)
  IRECVNUMP=NUMPP(IRECVSETA)
  CALL MPL_RECV(ZCOMRECV(1:IBUFRECV),KSOURCE=NPRCIDS(IRECV),KTAG=ITAG, &
   & KOUNT=ILREC,CDSTRING='GATHERCOST1:')  
  CALL GSTATS(668,1)
  IF (ILREC /= KDIM*IRECVNUMP)&
   & CALL ABOR1('GATHERCOST1: RECEIVED MESSAGE HAS WRONG LENGTH')  

!     3.    Store received contribution in the global arrays
!           ------------------------------------------------

  II=0
  DO JMLOC=1,IRECVNUMP
    IM=NALLMS(NPTRMS(IRECVSETA)-1+JMLOC)
    DO J1=1,KDIM
      II=II+1
      PFJCCOSTG(J1,IM)=ZCOMRECV(II)
    ENDDO
  ENDDO

ENDDO
CALL GSTATS_BARRIER2(777)

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('GATHERCOST1',1,ZHOOK_HANDLE)
END SUBROUTINE GATHERCOST1
