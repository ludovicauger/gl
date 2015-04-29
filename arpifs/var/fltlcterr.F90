SUBROUTINE FLTLCTERR
!
!*** *FLTLCTERR*
!
!   Purpose.
!   --------
!      To apply a spectral filter.
!      This removes much of the random noise produced
!      by the randomization method.
!
!   Interface.
!   ----------
!
!   Externals.
!   ----------
!
!   Reference.
!   ----------
!   applyies a spectral filter to the components of the Local Correlation Tensor
!
!   Author.
!   -------
!   Y. Michel, 2014. from FLTBGERR
!
!   Modifications.
!   --------------
!
!-----------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMLAP   , ONLY : YRLAP
USE YOMGEM   , ONLY : YRGEM
USE YOMCST   , ONLY : RPI
USE YOMCT0   , ONLY : LECMWF
USE YOMVAR   , ONLY : NOANEF, NBGTRUNC
USE YOMANEB  , ONLY : DERZANEBUF, DERMANEBUF, DERZMANEBUF, &
     & NANEBRAD, NANEBRH2, NANEBU10, NANEBV10, NANEBT2, NANERADS, &
     & NANEBVO, NANEBT, NANEBSP, NANEBQ, NANEBU, NANEBV

!-----------------------------------------------------------------------
IMPLICIT NONE

REAL(KIND=JPRB) :: zderzane(YRDIM%NPROMA,NOANEF),zderzspec(NOANEF,YRDIM%NSPEC2),zderzreel(YRGEM%NGPTOT,NOANEF)
REAL(KIND=JPRB) :: zdermane(YRDIM%NPROMA,NOANEF),zdermspec(NOANEF,YRDIM%NSPEC2),zdermreel(YRGEM%NGPTOT,NOANEF)
REAL(KIND=JPRB) :: zderzmane(YRDIM%NPROMA,NOANEF),zderzmspec(NOANEF,YRDIM%NSPEC2),zderzmreel(YRGEM%NGPTOT,NOANEF)

INTEGER(KIND=JPIM) :: iendc,im,inm,istc,j,jir,jk,jkglo,jmloc,jn
REAL(KIND=JPRB) :: zfilt
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "reespe.intfb.h"
#include "sc2rdg.intfb.h"
#include "sc2wrg.intfb.h"
#include "speree.intfb.h"
!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('FLTLCTERR',0,ZHOOK_HANDLE)

ASSOCIATE(NFLEVG=>YRDIMV%NFLEVG, &
 & NSPEC2=>YRDIM%NSPEC2, NPROMA=>YRDIM%NPROMA, NSMAX=>YRDIM%NSMAX, &
 & NUMP=>YRDIM%NUMP, &
 & NGPTOT=>YRGEM%NGPTOT)
!-----------------------------------------------------------------------

!--- copy analysis errors into zreel
MESSP_LOOP_1 : do jkglo=1,NGPTOT,NPROMA
   istc=1
   iendc=min(NPROMA,NGPTOT-jkglo+1)
   call SC2RDG (DERZANEBUF,jkglo,istc,iendc,zderzane)
   call SC2RDG (DERMANEBUF,jkglo,istc,iendc,zdermane)
   call SC2RDG (DERZMANEBUF,jkglo,istc,iendc,zderzmane)
   do j=1,NOANEF
      do jk=istc,iendc
         zderzreel(jk+jkglo-1,j) = zderzane(jk,j)
         zdermreel(jk+jkglo-1,j) = zdermane(jk,j)
         zderzmreel(jk+jkglo-1,j) = zderzmane(jk,j)
      enddo
   enddo
enddo MESSP_LOOP_1

!--- transform to spectral space (for filtering)
zderzspec(:,:) = 0.0_JPRB   ! Protection for NPRGPEW > 1
zdermspec(:,:) = 0.0_JPRB   ! Protection for NPRGPEW > 1
zderzmspec(:,:) = 0.0_JPRB   ! Protection for NPRGPEW > 1
call REESPE (NOANEF,NOANEF,zderzspec,zderzreel)
call REESPE (NOANEF,NOANEF,zdermspec,zdermreel)
call REESPE (NOANEF,NOANEF,zderzmspec,zderzmreel)

!--- filter
DO jmloc=1,NUMP
   im=YRLAP%MYMS(jmloc)
   do jir=0,MIN(1,im)
      do jn=im,NSMAX
         zfilt = cos(0.5_JPRB*RPI*REAL(MIN(jn,NBGTRUNC),JPRB)/ &
              &                       REAL(NBGTRUNC,JPRB))**2
         inm  = YRLAP%NASM0(im)+(jn-im)*2+jir
         zderzspec(:,inm) = zderzspec(:,inm) * zfilt
         zdermspec(:,inm) = zdermspec(:,inm) * zfilt
         zderzmspec(:,inm) = zderzmspec(:,inm) * zfilt
      enddo
   enddo
enddo
call SPEREE (NOANEF,NOANEF,zderzspec,zderzreel)
call SPEREE (NOANEF,NOANEF,zdermspec,zdermreel)
call SPEREE (NOANEF,NOANEF,zderzmspec,zderzmreel)

!--- copy errors back into the analysis error buffer
MESSP_LOOP_2 : do jkglo=1,NGPTOT,NPROMA
   istc=1
   iendc=min(NPROMA,NGPTOT-jkglo+1)
   call SC2RDG (DERZANEBUF,jkglo,istc,iendc,zderzane)
   call SC2RDG (DERMANEBUF,jkglo,istc,iendc,zdermane)
   call SC2RDG (DERZMANEBUF,jkglo,istc,iendc,zderzmane)
   DO j=1,NOANEF
      IF(j >= NANEBRAD+1.AND. j <= NANEBRAD+NANERADS .AND.LECMWF) CYCLE
      IF(ANY(j-1 == (/NANEBRH2,NANEBU10,NANEBV10,NANEBT2/))) CYCLE
      DO jk=istc,iendc
         zderzane(jk,j) = zderzreel(jk+jkglo-1,j)
         zdermane(jk,j) = zdermreel(jk+jkglo-1,j)
         zderzmane(jk,j) = zderzmreel(jk+jkglo-1,j)
      ENDDO
   ENDDO
   call SC2WRG (DERZANEBUF,jkglo,istc,iendc,zderzane)
   call SC2WRG (DERMANEBUF,jkglo,istc,iendc,zdermane)
   call SC2WRG (DERZMANEBUF,jkglo,istc,iendc,zderzmane)
enddo MESSP_LOOP_2
!-----------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('FLTLCTERR',1,ZHOOK_HANDLE)

!-----------------------------------------------------------------------
END SUBROUTINE FLTLCTERR
