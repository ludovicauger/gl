SUBROUTINE VEC2DERGP(CDCONF,PU,PV,PT,PQ,PDIV,PVOR,PSP)

!*** *VEC2DERGP*

!   Purpose.
!   --------
!      To transform a control vector to grid point space and accumulate
!      sums of squares of hor. derivatives of normalized gridpoint values

!   Interface.
!   ----------

!      CALL VEC2DERGP

!   Explicit Arguments:
!                     cdconf   - 'A' => add squares of gridpoint values
!                                'B' => subtract squares of point values
!                     pu       - gridpoint values of zonal wind
!                     pv       - gridpoint values of meridional wind
!                     pt       - gridpoint values of temperature
!                     pq       - gridpoint values of relative humidity
!                     pdiv     - gridpoint values of divergence
!                     pvor     - gridpoint values of vorticity

!   Implicit Arguments:
!                     anebuf   - gridpoint buffer for analysis errors
!                     derXanebuf  - gridpoint buffers for accumulating 
!                                   derivatives of normalized analysis errors

!   Externals.
!   ----------

!   Reference.
!   ----------
!   See Michel (QJRMS 2013), Ménétrier et. al (QJRMS 2014), Michel and Legrand (TellusA 2014)
!   This is basically vec2gp (for standard variables), but:
!   - fields are normalized by their standard deviations (which are stored in ANEBUF)
!   - spatial derivatives are taken using spectral/inverse transforms
!   - tensor is expressed from (co)variances of the spatial derivatives of the normalized fields

!   Author.
!   -------
!    Yann Michel (from vec2gp and fltbgerr) Oct. 2014

!   Modifications.
!   --------------
!
!-----------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMVAR   , ONLY : NOANEF  
USE YOMANEB  , ONLY : NANEBU, NANEBV, NANEBQ,   NANEBT, &
     & NANEBDIV, NANEBVO, NANEBSP, &
     & ANEBUF, DERZANEBUF, DERMANEBUF, DERZMANEBUF
USE YOMGEM   , ONLY : YRGEM
USE YOMLUN   , ONLY : NULOUT
!-----------------------------------------------------------------------

IMPLICIT NONE

CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PU(YRDIM%NPROMA,YRDIMV%NFLEVG,YRDIM%NGPBLKS) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PV(YRDIM%NPROMA,YRDIMV%NFLEVG,YRDIM%NGPBLKS) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PT(YRDIM%NPROMA,YRDIMV%NFLEVG,YRDIM%NGPBLKS) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQ(YRDIM%NPROMA,YRDIMV%NFLEVG,YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDIV(YRDIM%NPROMA,YRDIMV%NFLEVG,YRDIM%NGPBLKS) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVOR(YRDIM%NPROMA,YRDIMV%NFLEVG,YRDIM%NGPBLKS) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSP(YRDIM%NPROMA,YRDIM%NGPBLKS) 
!-----------------------------------------------------------------------
REAL(KIND=JPRB), DIMENSION(YRGEM%NGPTOT,YRDIMV%NFLEVG)  :: ZU,ZV,ZT,ZQ,ZDIV,ZVOR
REAL(KIND=JPRB), DIMENSION(YRGEM%NGPTOT)         :: ZSP
REAL(KIND=JPRB), DIMENSION(YRGEM%NGPTOT,YRDIMV%NFLEVG)  :: ZREEL, ZREELZ, ZREELM
REAL(KIND=JPRB), DIMENSION(YRDIMV%NFLEVG,YRDIM%NSPEC2) :: ZSPEC
!-----------------------------------------------------------------------
REAL(KIND=JPRB),TARGET  :: zane   (YRDIM%NPROMA,NOANEF,YRDIM%NGPBLKS)
REAL(KIND=JPRB),POINTER :: zaneu  (:,:,:)
REAL(KIND=JPRB),POINTER :: zanev  (:,:,:)
REAL(KIND=JPRB),POINTER :: zaneq  (:,:,:)
REAL(KIND=JPRB),POINTER :: zanet  (:,:,:)
REAL(KIND=JPRB),POINTER :: zanediv(:,:,:)
REAL(KIND=JPRB),POINTER :: zanevor(:,:,:)
REAL(KIND=JPRB),POINTER :: zanesp (:,:)
!-----------------------------------------------------------------------
REAL(KIND=JPRB),TARGET  :: zderzane   (YRDIM%NPROMA,NOANEF,YRDIM%NGPBLKS)
REAL(KIND=JPRB),POINTER :: zderzaneu  (:,:,:)
REAL(KIND=JPRB),POINTER :: zderzanev  (:,:,:)
REAL(KIND=JPRB),POINTER :: zderzaneq  (:,:,:)
REAL(KIND=JPRB),POINTER :: zderzanet  (:,:,:)
REAL(KIND=JPRB),POINTER :: zderzanediv(:,:,:)
REAL(KIND=JPRB),POINTER :: zderzanevor(:,:,:)
REAL(KIND=JPRB),POINTER :: zderzanesp (:,:)
REAL(KIND=JPRB),TARGET  :: zdermane   (YRDIM%NPROMA,NOANEF,YRDIM%NGPBLKS)
REAL(KIND=JPRB),POINTER :: zdermaneu  (:,:,:)
REAL(KIND=JPRB),POINTER :: zdermanev  (:,:,:)
REAL(KIND=JPRB),POINTER :: zdermaneq  (:,:,:)
REAL(KIND=JPRB),POINTER :: zdermanet  (:,:,:)
REAL(KIND=JPRB),POINTER :: zdermanediv(:,:,:)
REAL(KIND=JPRB),POINTER :: zdermanevor(:,:,:)
REAL(KIND=JPRB),POINTER :: zdermanesp (:,:)
REAL(KIND=JPRB),TARGET  :: zderzmane   (YRDIM%NPROMA,NOANEF,YRDIM%NGPBLKS)
REAL(KIND=JPRB),POINTER :: zderzmaneu  (:,:,:)
REAL(KIND=JPRB),POINTER :: zderzmanev  (:,:,:)
REAL(KIND=JPRB),POINTER :: zderzmaneq  (:,:,:)
REAL(KIND=JPRB),POINTER :: zderzmanet  (:,:,:)
REAL(KIND=JPRB),POINTER :: zderzmanediv(:,:,:)
REAL(KIND=JPRB),POINTER :: zderzmanevor(:,:,:)
REAL(KIND=JPRB),POINTER :: zderzmanesp (:,:)
!-----------------------------------------------------------------------
INTEGER(KIND=JPIM) :: ISTC,IENDC,JLEV,JROF,JKGLO,IBL
REAL(KIND=JPRB) :: ZSIGN
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-----------------------------------------------------------------------
#include "sc2rdg.intfb.h"
#include "sc2wrg.intfb.h"
#include "reespe.intfb.h"
#include "speree.intfb.h"
!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('VEC2DERGP',0,ZHOOK_HANDLE)

ASSOCIATE(NFLEVG=>YRDIMV%NFLEVG, &
 & NPROMA=>YRDIM%NPROMA, &
 & NSPEC2=>YRDIM%NSPEC2, &
 & NGPTOT=>YRGEM%NGPTOT)
!----------------------------------------------------------------------- 
WRITE (NULOUT,*) 'set up pointers'
! pointers for sigmab[e] buffer
zaneu  => zane(:,NANEBU +1 : NANEBU +NFLEVG,:)
zanev  => zane(:,NANEBV +1 : NANEBV +NFLEVG,:)
zaneq  => zane(:,NANEBQ +1 : NANEBQ +NFLEVG,:)
zanet  => zane(:,NANEBT +1 : NANEBT +NFLEVG,:)
zanediv=> zane(:,NANEBDIV+1 : NANEBDIV+NFLEVG,:)
zanevor=> zane(:,NANEBVO+1 : NANEBVO+NFLEVG,:)
zanesp => zane(:,NANEBSP+1,:)
! pointers for sigmab[d/dz [e/sigmab]] buffer
zderzaneu  => zderzane(:,NANEBU +1 : NANEBU +NFLEVG,:)
zderzanev  => zderzane(:,NANEBV +1 : NANEBV +NFLEVG,:)
zderzaneq  => zderzane(:,NANEBQ +1 : NANEBQ +NFLEVG,:)
zderzanet  => zderzane(:,NANEBT +1 : NANEBT +NFLEVG,:)
zderzanediv=> zderzane(:,NANEBDIV+1 : NANEBDIV+NFLEVG,:)
zderzanevor=> zderzane(:,NANEBVO+1 : NANEBVO+NFLEVG,:)
zderzanesp => zderzane(:,NANEBSP+1,:)
! pointers for sigmab[d/dm [e/sigmab]] buffer
zdermaneu  => zdermane(:,NANEBU +1 : NANEBU +NFLEVG,:)
zdermanev  => zdermane(:,NANEBV +1 : NANEBV +NFLEVG,:)
zdermaneq  => zdermane(:,NANEBQ +1 : NANEBQ +NFLEVG,:)
zdermanet  => zdermane(:,NANEBT +1 : NANEBT +NFLEVG,:)
zdermanediv=> zdermane(:,NANEBDIV+1 : NANEBDIV+NFLEVG,:)
zdermanevor=> zdermane(:,NANEBVO+1 : NANEBVO+NFLEVG,:)
zdermanesp => zdermane(:,NANEBSP+1,:)
! pointers for cross-term
zderzmaneu  => zderzmane(:,NANEBU +1 : NANEBU +NFLEVG,:)
zderzmanev  => zderzmane(:,NANEBV +1 : NANEBV +NFLEVG,:)
zderzmaneq  => zderzmane(:,NANEBQ +1 : NANEBQ +NFLEVG,:)
zderzmanet  => zderzmane(:,NANEBT +1 : NANEBT +NFLEVG,:)
zderzmanediv=> zderzmane(:,NANEBDIV+1 : NANEBDIV+NFLEVG,:)
zderzmanevor=> zderzmane(:,NANEBVO+1 : NANEBVO+NFLEVG,:)
zderzmanesp => zderzmane(:,NANEBSP+1,:)
!--- decide whether to add or subtract squares
if (cdconf == 'A') then
  ZSIGN =  1.0_JPRB
else
  ZSIGN = -1.0_JPRB
endif
!WRITE (NULOUT,*) 'read analysis error buffer ANEBUF'
!--- read analysis error buffer
DO JKGLO=1,NGPTOT,NPROMA
   ISTC=1
   IENDC=MIN(NPROMA,NGPTOT-JKGLO+1)
   IBL=(JKGLO-1)/NPROMA+1
   call SC2RDG(ANEBUF,JKGLO,ISTC,IENDC,zane(:,:,IBL))
ENDDO
!WRITE (NULOUT,*) 'read buffers DERZANEBUF/DERMANEBUF/DERZMANEBUF'
!--- read buffer for accumulationg squares of the derivatives 
! of the normalized analysis errors
DO JKGLO=1,NGPTOT,NPROMA
   ISTC=1
   IENDC=MIN(NPROMA,NGPTOT-JKGLO+1)
   IBL=(JKGLO-1)/NPROMA+1
   call SC2RDG (DERZANEBUF,JKGLO,ISTC,IENDC,zderzane(:,:,IBL))
   call SC2RDG (DERMANEBUF,JKGLO,ISTC,IENDC,zdermane(:,:,IBL))
   call SC2RDG (DERZMANEBUF,JKGLO,ISTC,IENDC,zderzmane(:,:,IBL))
ENDDO
!WRITE (NULOUT,*) 'NORMALIZE by sigmab and take from NPROMA blocks to NGPTOT'
!--- NORMALIZE by sigmab and take from NPROMA blocks to NGPTOT
DO JKGLO=1,NGPTOT,NPROMA
   ISTC=1
   IENDC=MIN(NPROMA,NGPTOT-JKGLO+1)
   IBL=(JKGLO-1)/NPROMA+1
   DO JLEV=1,NFLEVG
      DO JROF=ISTC,IENDC
         ZU(JROF+JKGLO-1,JLEV)=PU(JROF,JLEV,IBL)/SQRT(MAX(TINY(1.0_JPRB),zaneu(JROF,JLEV,IBL)))
         ZV(JROF+JKGLO-1,JLEV)=PV(JROF,JLEV,IBL)/SQRT(MAX(TINY(1.0_JPRB),zanev(JROF,JLEV,IBL)))
         ZT(JROF+JKGLO-1,JLEV)=PT(JROF,JLEV,IBL)/SQRT(MAX(TINY(1.0_JPRB),zanet(JROF,JLEV,IBL)))
         ZQ(JROF+JKGLO-1,JLEV)=PQ(JROF,JLEV,IBL)/SQRT(MAX(TINY(1.0_JPRB),zaneq(JROF,JLEV,IBL)))
         ZDIV(JROF+JKGLO-1,JLEV)=PDIV(JROF,JLEV,IBL)/SQRT(MAX(TINY(1.0_JPRB),zanediv(JROF,JLEV,IBL)))
         ZVOR(JROF+JKGLO-1,JLEV)=PVOR(JROF,JLEV,IBL)/SQRT(MAX(TINY(1.0_JPRB),zanevor(JROF,JLEV,IBL)))
      ENDDO
   ENDDO
   DO JROF=ISTC,IENDC
      ZSP(JROF+JKGLO-1)=PSP(JROF,IBL)/SQRT(MAX(TINY(1.0_JPRB),zanesp(JROF,IBL)))
   ENDDO
ENDDO
!--Write some fields to be sure everything is OK
!CDFILE='u3dfield'
!CALL WRITE3DF(ZU,CDFILE,NGRBU)

! u
!WRITE (NULOUT,*) 'u: spatial derivatives and accumulate'
!--- take spatial derivatives by (inverse) transforming to spectral space
CALL REESPE (NFLEVG,NFLEVG,ZSPEC,ZU)
CALL SPEREE (NFLEVG,NFLEVG,ZSPEC,ZREEL,ZREELZ,ZREELM)
!CDFILE='zu3dfield'
!CALL WRITE3DF(ZREELZ,CDFILE,NGRBU)
!CDFILE='mu3dfield'
!CALL WRITE3DF(ZREELM,CDFILE,NGRBU)
!--- take from NGPTOT to NPROMA blocks and accumulate model upper air variances
DO JKGLO=1,NGPTOT,NPROMA
   ISTC=1
   IENDC=MIN(NPROMA,NGPTOT-JKGLO+1)
   IBL=(JKGLO-1)/NPROMA+1
   DO JLEV=1,NFLEVG
      DO JROF=ISTC,IENDC
         zderzaneu (JROF,JLEV,IBL) = zderzaneu(JROF,JLEV,IBL)+ZSIGN*ZREELZ(JROF+JKGLO-1,JLEV)**2
         zdermaneu (JROF,JLEV,IBL) = zdermaneu(JROF,JLEV,IBL)+ZSIGN*ZREELM(JROF+JKGLO-1,JLEV)**2
         zderzmaneu(JROF,JLEV,IBL) = zderzmaneu(JROF,JLEV,IBL)+ZSIGN*ZREELM(JROF+JKGLO-1,JLEV)*ZREELZ(JROF+JKGLO-1,JLEV) !debug
! just to verify the computation of variances
!         zderzaneu (JROF,JLEV,IBL) = zderzaneu(JROF,JLEV,IBL)+ZSIGN*ZU(JROF+JKGLO-1,JLEV)**2
!         zdermaneu (JROF,JLEV,IBL) = zdermaneu(JROF,JLEV,IBL)+ZSIGN*ZU(JROF+JKGLO-1,JLEV)**2
!         zderzmaneu(JROF,JLEV,IBL) = zdermaneu(JROF,JLEV,IBL)+ZSIGN*ZREELM(JROF+JKGLO-1,JLEV)*ZREELZ(JROF+JKGLO-1,JLEV)
      ENDDO
   ENDDO
ENDDO

! v
!WRITE (NULOUT,*) 'v: spatial derivatives and accumulate'
!--- take spatial derivatives by (inverse) transforming to spectral space
CALL REESPE (NFLEVG,NFLEVG,ZSPEC,ZV)
CALL SPEREE (NFLEVG,NFLEVG,ZSPEC,ZREEL,ZREELZ,ZREELM)
!--- take from NGPTOT to NPROMA blocks and accumulate model upper air variances
DO JKGLO=1,NGPTOT,NPROMA
   ISTC=1
   IENDC=MIN(NPROMA,NGPTOT-JKGLO+1)
   IBL=(JKGLO-1)/NPROMA+1
   DO JLEV=1,NFLEVG
      DO JROF=ISTC,IENDC
         zderzanev (JROF,JLEV,IBL) = zderzanev(JROF,JLEV,IBL)+ZSIGN*ZREELZ(JROF+JKGLO-1,JLEV)**2
         zdermanev (JROF,JLEV,IBL) = zdermanev(JROF,JLEV,IBL)+ZSIGN*ZREELM(JROF+JKGLO-1,JLEV)**2
         zderzmanev(JROF,JLEV,IBL) = zderzmanev(JROF,JLEV,IBL)+ZSIGN*ZREELM(JROF+JKGLO-1,JLEV)*ZREELZ(JROF+JKGLO-1,JLEV)
      ENDDO
   ENDDO
ENDDO

! t
!WRITE (NULOUT,*) 't: spatial derivatives and accumulate'
!--- take spatial derivatives by (inverse) transforming to spectral space
CALL REESPE (NFLEVG,NFLEVG,ZSPEC,ZT)
CALL SPEREE (NFLEVG,NFLEVG,ZSPEC,ZREEL,ZREELZ,ZREELM)
!--- take from NGPTOT to NPROMA blocks and accumulate model upper air variances
DO JKGLO=1,NGPTOT,NPROMA
   ISTC=1
   IENDC=MIN(NPROMA,NGPTOT-JKGLO+1)
   IBL=(JKGLO-1)/NPROMA+1
   DO JLEV=1,NFLEVG
      DO JROF=ISTC,IENDC
         zderzanet (JROF,JLEV,IBL) = zderzanet(JROF,JLEV,IBL)+ZSIGN*ZREELZ(JROF+JKGLO-1,JLEV)**2
         zdermanet (JROF,JLEV,IBL) = zdermanet(JROF,JLEV,IBL)+ZSIGN*ZREELM(JROF+JKGLO-1,JLEV)**2
         zderzmanet(JROF,JLEV,IBL) = zderzmanet(JROF,JLEV,IBL)+ZSIGN*ZREELM(JROF+JKGLO-1,JLEV)*ZREELZ(JROF+JKGLO-1,JLEV)
      ENDDO
   ENDDO
ENDDO

! q
!WRITE (NULOUT,*) 'q: spatial derivatives and accumulate'
!--- take spatial derivatives by (inverse) transforming to spectral space
CALL REESPE (NFLEVG,NFLEVG,ZSPEC,ZQ)
CALL SPEREE (NFLEVG,NFLEVG,ZSPEC,ZREEL,ZREELZ,ZREELM)
!--- take from NGPTOT to NPROMA blocks and accumulate model upper air variances
DO JKGLO=1,NGPTOT,NPROMA
   ISTC=1
   IENDC=MIN(NPROMA,NGPTOT-JKGLO+1)
   IBL=(JKGLO-1)/NPROMA+1
   DO JLEV=1,NFLEVG
      DO JROF=ISTC,IENDC
         zderzaneq (JROF,JLEV,IBL) = zderzaneq(JROF,JLEV,IBL)+ZSIGN*ZREELZ(JROF+JKGLO-1,JLEV)**2
         zdermaneq (JROF,JLEV,IBL) = zdermaneq(JROF,JLEV,IBL)+ZSIGN*ZREELM(JROF+JKGLO-1,JLEV)**2
         zderzmaneq(JROF,JLEV,IBL) = zderzmaneq(JROF,JLEV,IBL)+ZSIGN*ZREELM(JROF+JKGLO-1,JLEV)*ZREELZ(JROF+JKGLO-1,JLEV)
      ENDDO
   ENDDO
ENDDO

! div
!WRITE (NULOUT,*) 'div: spatial derivatives and accumulate'
!--- take spatial derivatives by (inverse) transforming to spectral space
CALL REESPE (NFLEVG,NFLEVG,ZSPEC,ZDIV)
CALL SPEREE (NFLEVG,NFLEVG,ZSPEC,ZREEL,ZREELZ,ZREELM)
!--- take from NGPTOT to NPROMA blocks and accumulate model upper air variances
DO JKGLO=1,NGPTOT,NPROMA
   ISTC=1
   IENDC=MIN(NPROMA,NGPTOT-JKGLO+1)
   IBL=(JKGLO-1)/NPROMA+1
   DO JLEV=1,NFLEVG
      DO JROF=ISTC,IENDC
         zderzanediv (JROF,JLEV,IBL) = zderzanediv(JROF,JLEV,IBL)+ZSIGN*ZREELZ(JROF+JKGLO-1,JLEV)**2
         zdermanediv (JROF,JLEV,IBL) = zdermanediv(JROF,JLEV,IBL)+ZSIGN*ZREELM(JROF+JKGLO-1,JLEV)**2
         zderzmanediv(JROF,JLEV,IBL) = zderzmanediv(JROF,JLEV,IBL)+ZSIGN*ZREELM(JROF+JKGLO-1,JLEV)*ZREELZ(JROF+JKGLO-1,JLEV)
      ENDDO
   ENDDO
ENDDO

! vor
!WRITE (NULOUT,*) 'vor: spatial derivatives and accumulate'
!--- take spatial derivatives by (inverse) transforming to spectral space
CALL REESPE (NFLEVG,NFLEVG,ZSPEC,ZVOR)
CALL SPEREE (NFLEVG,NFLEVG,ZSPEC,ZREEL,ZREELZ,ZREELM)
!--- take from NGPTOT to NPROMA blocks and accumulate model upper air variances
DO JKGLO=1,NGPTOT,NPROMA
   ISTC=1
   IENDC=MIN(NPROMA,NGPTOT-JKGLO+1)
   IBL=(JKGLO-1)/NPROMA+1
   DO JLEV=1,NFLEVG
      DO JROF=ISTC,IENDC
         zderzanevor (JROF,JLEV,IBL) = zderzanevor(JROF,JLEV,IBL)+ZSIGN*ZREELZ(JROF+JKGLO-1,JLEV)**2
         zdermanevor (JROF,JLEV,IBL) = zdermanevor(JROF,JLEV,IBL)+ZSIGN*ZREELM(JROF+JKGLO-1,JLEV)**2
         zderzmanevor(JROF,JLEV,IBL) = zderzmanevor(JROF,JLEV,IBL)+ZSIGN*ZREELM(JROF+JKGLO-1,JLEV)*ZREELZ(JROF+JKGLO-1,JLEV)
      ENDDO
   ENDDO
ENDDO

! sp
!WRITE (NULOUT,*) 'sp: spatial derivatives and accumulate'
!--- take spatial derivatives by (inverse) transforming to spectral space
CALL REESPE (1,1,ZSPEC,ZSP)
CALL SPEREE (1,1,ZSPEC,ZREEL,ZREELZ,ZREELM)
!--- take from NGPTOT to NPROMA blocks and accumulate surface variances
DO JKGLO=1,NGPTOT,NPROMA
   ISTC=1
   IENDC=MIN(NPROMA,NGPTOT-JKGLO+1)
   IBL=(JKGLO-1)/NPROMA+1
   DO JROF=ISTC,IENDC
      zderzanesp (JROF,IBL) = zderzanesp(JROF,IBL)+ZSIGN*ZREELZ(JROF+JKGLO-1,1)**2
      zdermanesp (JROF,IBL) = zdermanesp(JROF,IBL)+ZSIGN*ZREELM(JROF+JKGLO-1,1)**2
      zderzmanesp(JROF,IBL) = zderzmanesp(JROF,IBL)+ZSIGN*ZREELM(JROF+JKGLO-1,1)*ZREELZ(JROF+JKGLO-1,1)
   ENDDO
ENDDO

!WRITE (NULOUT,*) 'VEC2DERGP:: write buffers'
!--- write buffers
DO JKGLO=1,NGPTOT,NPROMA
   ISTC=1
   IENDC=MIN(NPROMA,NGPTOT-JKGLO+1)
   IBL=(JKGLO-1)/NPROMA+1
   call SC2WRG(DERZANEBUF,JKGLO,ISTC,IENDC,zderzane(:,:,IBL))
   call SC2WRG(DERMANEBUF,JKGLO,ISTC,IENDC,zdermane(:,:,IBL))
   call SC2WRG(DERZMANEBUF,JKGLO,ISTC,IENDC,zderzmane(:,:,IBL))
ENDDO

!-----------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('VEC2DERGP',1,ZHOOK_HANDLE)

END SUBROUTINE VEC2DERGP
