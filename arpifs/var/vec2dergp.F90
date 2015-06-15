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
REAL(KIND=JPRB),TARGET  :: ZANE   (YRDIM%NPROMA,NOANEF,YRDIM%NGPBLKS)
REAL(KIND=JPRB),POINTER :: ZANEU  (:,:,:)
REAL(KIND=JPRB),POINTER :: ZANEV  (:,:,:)
REAL(KIND=JPRB),POINTER :: ZANEQ  (:,:,:)
REAL(KIND=JPRB),POINTER :: ZANET  (:,:,:)
REAL(KIND=JPRB),POINTER :: ZANEDIV(:,:,:)
REAL(KIND=JPRB),POINTER :: ZANEVOR(:,:,:)
REAL(KIND=JPRB),POINTER :: ZANESP (:,:)
!-----------------------------------------------------------------------
REAL(KIND=JPRB),TARGET  :: ZDERZANE   (YRDIM%NPROMA,NOANEF,YRDIM%NGPBLKS)
REAL(KIND=JPRB),POINTER :: ZDERZANEU  (:,:,:)
REAL(KIND=JPRB),POINTER :: ZDERZANEV  (:,:,:)
REAL(KIND=JPRB),POINTER :: ZDERZANEQ  (:,:,:)
REAL(KIND=JPRB),POINTER :: ZDERZANET  (:,:,:)
REAL(KIND=JPRB),POINTER :: ZDERZANEDIV(:,:,:)
REAL(KIND=JPRB),POINTER :: ZDERZANEVOR(:,:,:)
REAL(KIND=JPRB),POINTER :: ZDERZANESP (:,:)
REAL(KIND=JPRB),TARGET  :: ZDERMANE   (YRDIM%NPROMA,NOANEF,YRDIM%NGPBLKS)
REAL(KIND=JPRB),POINTER :: ZDERMANEU  (:,:,:)
REAL(KIND=JPRB),POINTER :: ZDERMANEV  (:,:,:)
REAL(KIND=JPRB),POINTER :: ZDERMANEQ  (:,:,:)
REAL(KIND=JPRB),POINTER :: ZDERMANET  (:,:,:)
REAL(KIND=JPRB),POINTER :: ZDERMANEDIV(:,:,:)
REAL(KIND=JPRB),POINTER :: ZDERMANEVOR(:,:,:)
REAL(KIND=JPRB),POINTER :: ZDERMANESP (:,:)
REAL(KIND=JPRB),TARGET  :: ZDERZMANE   (YRDIM%NPROMA,NOANEF,YRDIM%NGPBLKS)
REAL(KIND=JPRB),POINTER :: ZDERZMANEU  (:,:,:)
REAL(KIND=JPRB),POINTER :: ZDERZMANEV  (:,:,:)
REAL(KIND=JPRB),POINTER :: ZDERZMANEQ  (:,:,:)
REAL(KIND=JPRB),POINTER :: ZDERZMANET  (:,:,:)
REAL(KIND=JPRB),POINTER :: ZDERZMANEDIV(:,:,:)
REAL(KIND=JPRB),POINTER :: ZDERZMANEVOR(:,:,:)
REAL(KIND=JPRB),POINTER :: ZDERZMANESP (:,:)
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
ZANEU  => ZANE(:,NANEBU +1 : NANEBU +NFLEVG,:)
ZANEV  => ZANE(:,NANEBV +1 : NANEBV +NFLEVG,:)
ZANEQ  => ZANE(:,NANEBQ +1 : NANEBQ +NFLEVG,:)
ZANET  => ZANE(:,NANEBT +1 : NANEBT +NFLEVG,:)
ZANEDIV=> ZANE(:,NANEBDIV+1 : NANEBDIV+NFLEVG,:)
ZANEVOR=> ZANE(:,NANEBVO+1 : NANEBVO+NFLEVG,:)
ZANESP => ZANE(:,NANEBSP+1,:)
! pointers for sigmab[d/dz [e/sigmab]] buffer
ZDERZANEU  => ZDERZANE(:,NANEBU +1 : NANEBU +NFLEVG,:)
ZDERZANEV  => ZDERZANE(:,NANEBV +1 : NANEBV +NFLEVG,:)
ZDERZANEQ  => ZDERZANE(:,NANEBQ +1 : NANEBQ +NFLEVG,:)
ZDERZANET  => ZDERZANE(:,NANEBT +1 : NANEBT +NFLEVG,:)
ZDERZANEDIV=> ZDERZANE(:,NANEBDIV+1 : NANEBDIV+NFLEVG,:)
ZDERZANEVOR=> ZDERZANE(:,NANEBVO+1 : NANEBVO+NFLEVG,:)
ZDERZANESP => ZDERZANE(:,NANEBSP+1,:)
! pointers for sigmab[d/dm [e/sigmab]] buffer
ZDERMANEU  => ZDERMANE(:,NANEBU +1 : NANEBU +NFLEVG,:)
ZDERMANEV  => ZDERMANE(:,NANEBV +1 : NANEBV +NFLEVG,:)
ZDERMANEQ  => ZDERMANE(:,NANEBQ +1 : NANEBQ +NFLEVG,:)
ZDERMANET  => ZDERMANE(:,NANEBT +1 : NANEBT +NFLEVG,:)
ZDERMANEDIV=> ZDERMANE(:,NANEBDIV+1 : NANEBDIV+NFLEVG,:)
ZDERMANEVOR=> ZDERMANE(:,NANEBVO+1 : NANEBVO+NFLEVG,:)
ZDERMANESP => ZDERMANE(:,NANEBSP+1,:)
! pointers for cross-term
ZDERZMANEU  => ZDERZMANE(:,NANEBU +1 : NANEBU +NFLEVG,:)
ZDERZMANEV  => ZDERZMANE(:,NANEBV +1 : NANEBV +NFLEVG,:)
ZDERZMANEQ  => ZDERZMANE(:,NANEBQ +1 : NANEBQ +NFLEVG,:)
ZDERZMANET  => ZDERZMANE(:,NANEBT +1 : NANEBT +NFLEVG,:)
ZDERZMANEDIV=> ZDERZMANE(:,NANEBDIV+1 : NANEBDIV+NFLEVG,:)
ZDERZMANEVOR=> ZDERZMANE(:,NANEBVO+1 : NANEBVO+NFLEVG,:)
ZDERZMANESP => ZDERZMANE(:,NANEBSP+1,:)
!--- decide whether to add or subtract squares
IF (CDCONF == 'A') THEN
  ZSIGN =  1.0_JPRB
ELSE
  ZSIGN = -1.0_JPRB
ENDIF
!WRITE (NULOUT,*) 'read analysis error buffer ANEBUF'
!--- read analysis error buffer
DO JKGLO=1,NGPTOT,NPROMA
   ISTC=1
   IENDC=MIN(NPROMA,NGPTOT-JKGLO+1)
   IBL=(JKGLO-1)/NPROMA+1
   CALL SC2RDG(ANEBUF,JKGLO,ISTC,IENDC,ZANE(:,:,IBL))
ENDDO
!WRITE (NULOUT,*) 'read buffers DERZANEBUF/DERMANEBUF/DERZMANEBUF'
!--- read buffer for accumulationg squares of the derivatives 
! of the normalized analysis errors
DO JKGLO=1,NGPTOT,NPROMA
   ISTC=1
   IENDC=MIN(NPROMA,NGPTOT-JKGLO+1)
   IBL=(JKGLO-1)/NPROMA+1
   CALL SC2RDG (DERZANEBUF,JKGLO,ISTC,IENDC,ZDERZANE(:,:,IBL))
   CALL SC2RDG (DERMANEBUF,JKGLO,ISTC,IENDC,ZDERMANE(:,:,IBL))
   CALL SC2RDG (DERZMANEBUF,JKGLO,ISTC,IENDC,ZDERZMANE(:,:,IBL))
ENDDO
!WRITE (NULOUT,*) 'NORMALIZE by sigmab and take from NPROMA blocks to NGPTOT'
!--- NORMALIZE by sigmab and take from NPROMA blocks to NGPTOT
DO JKGLO=1,NGPTOT,NPROMA
   ISTC=1
   IENDC=MIN(NPROMA,NGPTOT-JKGLO+1)
   IBL=(JKGLO-1)/NPROMA+1
   DO JLEV=1,NFLEVG
      DO JROF=ISTC,IENDC
         ZU(JROF+JKGLO-1,JLEV)=PU(JROF,JLEV,IBL)/SQRT(MAX(TINY(1.0_JPRB),ZANEU(JROF,JLEV,IBL)))
         ZV(JROF+JKGLO-1,JLEV)=PV(JROF,JLEV,IBL)/SQRT(MAX(TINY(1.0_JPRB),ZANEV(JROF,JLEV,IBL)))
         ZT(JROF+JKGLO-1,JLEV)=PT(JROF,JLEV,IBL)/SQRT(MAX(TINY(1.0_JPRB),ZANET(JROF,JLEV,IBL)))
         ZQ(JROF+JKGLO-1,JLEV)=PQ(JROF,JLEV,IBL)/SQRT(MAX(TINY(1.0_JPRB),ZANEQ(JROF,JLEV,IBL)))
         ZDIV(JROF+JKGLO-1,JLEV)=PDIV(JROF,JLEV,IBL)/SQRT(MAX(TINY(1.0_JPRB),ZANEDIV(JROF,JLEV,IBL)))
         ZVOR(JROF+JKGLO-1,JLEV)=PVOR(JROF,JLEV,IBL)/SQRT(MAX(TINY(1.0_JPRB),ZANEVOR(JROF,JLEV,IBL)))
      ENDDO
   ENDDO
   DO JROF=ISTC,IENDC
      ZSP(JROF+JKGLO-1)=PSP(JROF,IBL)/SQRT(MAX(TINY(1.0_JPRB),ZANESP(JROF,IBL)))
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
         ZDERZANEU (JROF,JLEV,IBL) = ZDERZANEU(JROF,JLEV,IBL)+ZSIGN*ZREELZ(JROF+JKGLO-1,JLEV)**2
         ZDERMANEU (JROF,JLEV,IBL) = ZDERMANEU(JROF,JLEV,IBL)+ZSIGN*ZREELM(JROF+JKGLO-1,JLEV)**2
         ZDERZMANEU(JROF,JLEV,IBL) = ZDERZMANEU(JROF,JLEV,IBL)+ZSIGN*ZREELM(JROF+JKGLO-1,JLEV)*ZREELZ(JROF+JKGLO-1,JLEV) !debug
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
         ZDERZANEV (JROF,JLEV,IBL) = ZDERZANEV(JROF,JLEV,IBL)+ZSIGN*ZREELZ(JROF+JKGLO-1,JLEV)**2
         ZDERMANEV (JROF,JLEV,IBL) = ZDERMANEV(JROF,JLEV,IBL)+ZSIGN*ZREELM(JROF+JKGLO-1,JLEV)**2
         ZDERZMANEV(JROF,JLEV,IBL) = ZDERZMANEV(JROF,JLEV,IBL)+ZSIGN*ZREELM(JROF+JKGLO-1,JLEV)*ZREELZ(JROF+JKGLO-1,JLEV)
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
         ZDERZANET (JROF,JLEV,IBL) = ZDERZANET(JROF,JLEV,IBL)+ZSIGN*ZREELZ(JROF+JKGLO-1,JLEV)**2
         ZDERMANET (JROF,JLEV,IBL) = ZDERMANET(JROF,JLEV,IBL)+ZSIGN*ZREELM(JROF+JKGLO-1,JLEV)**2
         ZDERZMANET(JROF,JLEV,IBL) = ZDERZMANET(JROF,JLEV,IBL)+ZSIGN*ZREELM(JROF+JKGLO-1,JLEV)*ZREELZ(JROF+JKGLO-1,JLEV)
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
         ZDERZANEQ (JROF,JLEV,IBL) = ZDERZANEQ(JROF,JLEV,IBL)+ZSIGN*ZREELZ(JROF+JKGLO-1,JLEV)**2
         ZDERMANEQ (JROF,JLEV,IBL) = ZDERMANEQ(JROF,JLEV,IBL)+ZSIGN*ZREELM(JROF+JKGLO-1,JLEV)**2
         ZDERZMANEQ(JROF,JLEV,IBL) = ZDERZMANEQ(JROF,JLEV,IBL)+ZSIGN*ZREELM(JROF+JKGLO-1,JLEV)*ZREELZ(JROF+JKGLO-1,JLEV)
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
         ZDERZANEDIV (JROF,JLEV,IBL) = ZDERZANEDIV(JROF,JLEV,IBL)+ZSIGN*ZREELZ(JROF+JKGLO-1,JLEV)**2
         ZDERMANEDIV (JROF,JLEV,IBL) = ZDERMANEDIV(JROF,JLEV,IBL)+ZSIGN*ZREELM(JROF+JKGLO-1,JLEV)**2
         ZDERZMANEDIV(JROF,JLEV,IBL) = ZDERZMANEDIV(JROF,JLEV,IBL)+ZSIGN*ZREELM(JROF+JKGLO-1,JLEV)*ZREELZ(JROF+JKGLO-1,JLEV)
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
         ZDERZANEVOR (JROF,JLEV,IBL) = ZDERZANEVOR(JROF,JLEV,IBL)+ZSIGN*ZREELZ(JROF+JKGLO-1,JLEV)**2
         ZDERMANEVOR (JROF,JLEV,IBL) = ZDERMANEVOR(JROF,JLEV,IBL)+ZSIGN*ZREELM(JROF+JKGLO-1,JLEV)**2
         ZDERZMANEVOR(JROF,JLEV,IBL) = ZDERZMANEVOR(JROF,JLEV,IBL)+ZSIGN*ZREELM(JROF+JKGLO-1,JLEV)*ZREELZ(JROF+JKGLO-1,JLEV)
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
      ZDERZANESP (JROF,IBL) = ZDERZANESP(JROF,IBL)+ZSIGN*ZREELZ(JROF+JKGLO-1,1)**2
      ZDERMANESP (JROF,IBL) = ZDERMANESP(JROF,IBL)+ZSIGN*ZREELM(JROF+JKGLO-1,1)**2
      ZDERZMANESP(JROF,IBL) = ZDERZMANESP(JROF,IBL)+ZSIGN*ZREELM(JROF+JKGLO-1,1)*ZREELZ(JROF+JKGLO-1,1)
   ENDDO
ENDDO

!WRITE (NULOUT,*) 'VEC2DERGP:: write buffers'
!--- write buffers
DO JKGLO=1,NGPTOT,NPROMA
   ISTC=1
   IENDC=MIN(NPROMA,NGPTOT-JKGLO+1)
   IBL=(JKGLO-1)/NPROMA+1
   CALL SC2WRG(DERZANEBUF,JKGLO,ISTC,IENDC,ZDERZANE(:,:,IBL))
   CALL SC2WRG(DERMANEBUF,JKGLO,ISTC,IENDC,ZDERMANE(:,:,IBL))
   CALL SC2WRG(DERZMANEBUF,JKGLO,ISTC,IENDC,ZDERZMANE(:,:,IBL))
ENDDO

!-----------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('VEC2DERGP',1,ZHOOK_HANDLE)

END SUBROUTINE VEC2DERGP
