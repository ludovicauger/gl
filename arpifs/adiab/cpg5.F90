SUBROUTINE CPG5(CDCONF,KNUMB,KSTGLO,KSLB2,PB1,PB2)

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NPROMA   ,NFLEVG
USE YOMSC2   , ONLY : NFLDSLB1 ,NFLDSLB2
USE YOMCT3   , ONLY : NSTEP
USE YOMTRSL  , ONLY : NTRSLTYPE
USE PTRSLB1  , ONLY : MSLB1U95 ,MSLB1V95 ,MSLB1SP95,&
           &MSLB1U05 ,MSLB1V05 ,MSLB1UR05,MSLB1VR05,&
           &MSLB1T95 ,MSLB1Q95 ,MSLB1O395,MSLB1C95 ,MSLB1T05 ,&
           &MSLB1C05 ,MSLB1WR05,MSLBUF1
USE PTRSLB2  , ONLY : MSLB2U15 ,MSLB2V15 ,MSLB2URL5,&
           &MSLB2VRL5,MSLB2WRL5,MSLBUF2
USE TRAJECTORY, ONLY : GET_TRAJ_SLAG

#ifdef DOC

!**** *CPG5* - Grid point calculations - 3-D model.

!     Purpose.
!     --------
!           Grid point calculations in dynamics - 3-D MODEL.
!     ****  Either repeats some trajectory calculations for
!     ****  the adjoint of the semi-Lagrangian scheme - or
!     ****  reads them back from additional trajectory storage.

!**   Interface.
!     ----------
!        *CALL* *CPG5(...)

!        Explicit arguments :
!        --------------------

!        CDCONF    : configuration of work                       (I)
!        KNUMB     : number of elements of arrays for which          
!                    computations are performed (MP version)     (I)
!        KSTGLO    : global offset (MP version)                  (I)
!        KSLB2     : currently useless   
!        PB1       : SL buffer for quantities to be interpolated (O)
!        PB2       : Buffer for t+dt quantities                  (O)

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        Calls RDSLTRAJ to get stored trajectory information.
!        Calls LACDYN if SL scheme.
!        Is called by SCAN2MAD

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Clive Temperton *ECMWF* (after CPG25)

!     Modifications.
!     --------------
!        Original : 99-10-19
!        C.Temperton: 00-02-08: MSLB1C0 included for SL TL/AD
!         (for improved vectorization in the "update loop" in LARCINAD)
!        Y.Tremolet: 01-03-29: New module for trajectory
!        K. YESSAD 04-JAN-2002: pruning (rm obsolete NVLAG=1, PCL05, PX05)
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

!     ------------------------------------------------------------------

! * INPUT:
CHARACTER*1,INTENT(IN) ::  CDCONF
INTEGER_M,INTENT(IN) ::  KNUMB
INTEGER_M,INTENT(IN) ::  KSTGLO
INTEGER_M,INTENT(IN) ::  KSLB2 

! * OUTPUT:
REAL_B,INTENT(OUT) ::  PB1(NPROMA,NFLDSLB1)
REAL_B,INTENT(OUT) ::  PB2(NPROMA,NFLDSLB2)

! * LOCAL INTEGER SCALARS:
INTEGER_M :: IST, IEND, JLEV, IBLK

!     ------------------------------------------------------------------

!       * Preliminary fill buffers with zero.

IST =1
IEND=KNUMB
PB1(IST:IEND,MSLBUF1:NFLDSLB1)=_ZERO_
PB2(IST:IEND,MSLBUF2:NFLDSLB2)=_ZERO_

IF (NTRSLTYPE == 1) THEN

  CALL ABOR1(' CPG5 - NTRSLTYPE=1 NOT CODED YET FOR 3-D MODEL')

ELSEIF (NTRSLTYPE == 2) THEN

  CALL GSTATS(15,0)
  IBLK=(KSTGLO-1)/NPROMA+1
  CALL GET_TRAJ_SLAG(PB1(1,MSLB1U95+1) , PB1(1,MSLB1V95+1) ,&
                   & PB1(1,MSLB1T95+1) , PB1(1,MSLB1Q95+1) ,&
                   & PB1(1,MSLB1O395+1), PB1(1,MSLB1C95+1) ,&
                   & PB1(1,MSLB1U05+1) , PB1(1,MSLB1V05+1) ,&
                   & PB1(1,MSLB1T05+1) , &
                   & PB2(1,MSLB2U15)   , PB2(1,MSLB2V15)   ,&
                   & PB1(1,MSLB1UR05+1), PB1(1,MSLB1VR05+1),&
                   & PB1(1,MSLB1WR05+1), PB2(1,MSLB2URL5)  ,&
                   & PB2(1,MSLB2VRL5)  , PB2(1,MSLB2WRL5)  ,&
                   & PB1(1,MSLB1SP95)  , &
                   & NSTEP,IBLK,IST,IEND)
  CALL GSTATS(15,1)

! Copy SP95 to C05 (multiple copies):
  DO JLEV=1,NFLEVG
    PB1(IST:IEND,MSLB1C05+JLEV)=PB1(IST:IEND,MSLB1SP95)
  ENDDO

ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE CPG5
