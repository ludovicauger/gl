subroutine vec2gpfe (knumb,kstglo,pgp3jb,pgp2jb)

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

!-----------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMJG    , ONLY : JB_STRUCT
USE YOMCVA   , ONLY : CVA_DATA

IMPLICIT NONE

!--- arguments

INTEGER(KIND=JPIM),INTENT(IN)    :: KNUMB 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTGLO 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGP3JB(YRDIM%NPROMA,YRDIMV%NFLEVG,CVA_DATA%NVA3D) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGP2JB(YRDIM%NPROMA,CVA_DATA%NVA2D) 
!--- locals

REAL(KIND=JPRB) :: zfce   (YRDIM%NPROMA,JB_STRUCT%JB_DATA%NOFCEF)

INTEGER(KIND=JPIM) :: ist, iend, istc, iendc, jlev, jrof, &
                    & IPTJB, JFIELD, IOFF
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "sc2rdg.intfb.h"
#include "sc2wrg.intfb.h"
!     ------------------------------------------------------------------

ASSOCIATE(NFLEVG=>YRDIMV%NFLEVG, &
 & NPROMA=>YRDIM%NPROMA)
IF (LHOOK) CALL DR_HOOK('VEC2GPFE',0,ZHOOK_HANDLE)

!--- read buffer

ist   = 1
iend  = knumb
istc  = 1
iendc = knumb

call SC2RDG (JB_STRUCT%JB_DATA%FCEBUF,kstglo,istc,iendc,zfce)

!--- accumulate

DO JFIELD=1,JB_STRUCT%CONFIG%N_SPJB_VARS
  IPTJB = JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTJB
  IOFF  = JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTFCE-1

  IF (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%L_IN_SPA2) THEN
!OCL NOVREC
    do jrof=ist,iend
      zfce(jrof,1+IOFF) = zfce(jrof,1+IOFF) + PGP2JB(jrof,IPTJB)**2
    enddo
  ELSE
    do jlev=1,NFLEVG
!OCL NOVREC
      do jrof=ist,iend
        zfce(jrof,jlev+IOFF) = &
             & zfce(jrof,jlev+IOFF) + PGP3JB(jrof,jlev,IPTJB)**2
      enddo
    enddo
  ENDIF
ENDDO


!--- write buffer

call SC2WRG (JB_STRUCT%JB_DATA%FCEBUF,kstglo,istc,iendc,zfce)

IF (LHOOK) CALL DR_HOOK('VEC2GPFE',1,ZHOOK_HANDLE)
END ASSOCIATE
end subroutine vec2gpfe
