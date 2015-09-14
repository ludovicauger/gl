SUBROUTINE VEC2GPFE(YDGEOMETRY,KNUMB,KSTGLO,PGP3JB,PGP2JB)

!*** *VEC2GPFE*

!   Purpose.
!   --------
!      To transform a control vector to grid point space and accumulate
!      sums of squares of gridpoint values

!   Interface.
!   ----------

!      CALL VEC2GPFE

!   Explicit Arguments:
!                     knumb    - number of values in buffer
!                     kstglo   - indexing for buffer: global start
!                     pgp3jb   - gridpoint values of 3d fields
!                     pgp2jb   - gridpoint values of 2d fields

!   Implicit Arguments:
!                     fcebuf   - gridpoint buffer for background errors

!   Externals.
!   ----------

!   Reference.
!   ----------
!      RD Tech Memo 220.

!   Author.
!   -------
!      Mike Fisher *ECMWF*

!   Modifications.
!   --------------
!      Original:     98/06/23 (Based on VEC2GP)
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!        M.Fisher      15-Feb-2013 CVA_DATA
!        O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument

!-----------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMJG    , ONLY : JB_STRUCT
USE YOMCVA   , ONLY : CVA_DATA

IMPLICIT NONE

!--- arguments

TYPE(GEOMETRY), INTENT(INOUT)    :: YDGEOMETRY
INTEGER(KIND=JPIM),INTENT(IN)    :: KNUMB 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTGLO 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGP3JB(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,CVA_DATA%NVA3D) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGP2JB(YDGEOMETRY%YRDIM%NPROMA,CVA_DATA%NVA2D) 
!--- locals

REAL(KIND=JPRB) :: ZFCE   (YDGEOMETRY%YRDIM%NPROMA,JB_STRUCT%JB_DATA%NOFCEF)

INTEGER(KIND=JPIM) :: IST, IEND, ISTC, IENDC, JLEV, JROF,&
                    & IPTJB, JFIELD, IOFF
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "sc2rdg.intfb.h"
#include "sc2wrg.intfb.h"
!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('VEC2GPFE',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NPROMA=>YDDIM%NPROMA, &
 & NFLEVG=>YDDIMV%NFLEVG)

!--- read buffer

IST   = 1
IEND  = KNUMB
ISTC  = 1
IENDC = KNUMB

CALL SC2RDG(YDGEOMETRY%YRDIM,JB_STRUCT%JB_DATA%FCEBUF,KSTGLO,ISTC,IENDC,ZFCE)

!--- accumulate

DO JFIELD=1,JB_STRUCT%CONFIG%N_SPJB_VARS
  IPTJB = JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTJB
  IOFF  = JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTFCE-1

  IF (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%L_IN_SPA2) THEN
!OCL NOVREC
    DO JROF=IST,IEND
      ZFCE(JROF,1+IOFF) = ZFCE(JROF,1+IOFF) + PGP2JB(JROF,IPTJB)**2
    ENDDO
  ELSE
    DO JLEV=1,NFLEVG
!OCL NOVREC
      DO JROF=IST,IEND
        ZFCE(JROF,JLEV+IOFF) =&
             & ZFCE(JROF,JLEV+IOFF) + PGP3JB(JROF,JLEV,IPTJB)**2
      ENDDO
    ENDDO
  ENDIF
ENDDO


!--- write buffer

CALL SC2WRG(YDGEOMETRY%YRDIM,JB_STRUCT%JB_DATA%FCEBUF,KSTGLO,ISTC,IENDC,ZFCE)

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('VEC2GPFE',1,ZHOOK_HANDLE)
END SUBROUTINE VEC2GPFE
