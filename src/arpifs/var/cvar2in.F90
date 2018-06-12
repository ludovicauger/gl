SUBROUTINE CVAR2IN(YDVAZX)

!     CVAR2IN : Transformation of model fields, inverse

!     Purpose: Transform from Jb-normalized departures w.r.t. background
!     --------           to model variables

!     Externals:
!     ----------

!     Author.    W. HECKLEY    *ECMWF*
!     -------

!     Modifications.
!     --------------
!      Mike Fisher 2001-12-03   Omega-equation balance operator
!      Y.Tremolet  2002-08-05   Use control_vectors.
!      D. Dee      2003-12-12   Variational bias correction
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Fisher      17-Mar-2004 Wavelet Jb
!      Y.Tremolet    18-Mar-2004 Model error change of variable
!      Y.Tremolet    10-Jun-2004 Initial condition optional in control vector
!      Y.Tremolet    27-Jul-2004 Improve model error
!      C.Soci        07-Oct-2004 set SPA1 to 0 when no initial condition
!      P.Burton :  29-09-04 LVARBC cleanup
!      C. Fischer    21-May-2005 really loop on lam1d cv component and scale by 
!                    its mean wind std dev
!      M.Fisher 15-Feb-2013 CVA_DATA
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN,    ONLY: NULOUT
USE YOMCT0   , ONLY : NCONF, LELAM
USE YOMJG    , ONLY : JB_STRUCT
USE YOMCVA   , ONLY : CVA_DATA
USE YOMGEM   , ONLY : NGPTOT
USE YOMANCS  , ONLY : RMDI
USE YOMVAR   , ONLY : LTOVSCV,  LVARBC, LCNTBAL
USE YOMSATS  , ONLY : TOVSCVX, TOVSCVER, NVATOVLEN
USE YOMDIM   , ONLY : NPROMA
USE YOMDIMV  , ONLY : NFLEVL, NFLEVG
USE YOMDIMO  , ONLY : NOBNTV
USE YOMTS    , ONLY : TSCVX, TSCVER
USE YOMMP    , ONLY : MYLEVS
USE YOMMODERR, ONLY : SPMODERR, GPMODERR, SPCTLMODERR, SPGPMODERR, NDIM_MODERR
USE YEMENSHYB, ONLY : INCRENS, LSIMPLE
USE YOMALPHA,  ONLY : ALPHA_CV
USE YEMLAP   , ONLY : YRLEP
USE YOMLAP   , ONLY : YRLAP
USE VARBC_SETUP,ONLY: YVARBC, NOBGROUP, NOBPARAM
USE CONTROL_VECTORS
USE GRIDPOINT_FIELDS_MIX, ONLY :ASSIGNMENT(=)

IMPLICIT NONE

TYPE(CONTROL_VECTOR),INTENT(IN) :: YDVAZX 

TYPE(control_vector) :: YLVAZX
INTEGER(KIND=JPIM) :: ii,jj,jf,js,il,jg,ibeg,iend,INGPBLKS
INTEGER(KIND=JPIM) :: jscale,jjs
REAL(KIND=JPRB), ALLOCATABLE :: ZGP3(:,:,:), ZGP2(:,:,:)
LOGICAL :: LL2DIMO
INTEGER(KIND=JPIM) :: ib(NOBGROUP),ie(NOBGROUP)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "cvar3in.intfb.h"
#include "sqrtqin.intfb.h"
#include "spec2grid.intfb.h"
#include "cvarbcin.intfb.h"
#include "jbtomodel.intfb.h"
#include "spec_split.intfb.h"
#include "gridpoint_norm.intfb.h"
#include "ens_contrib_tl.intfb.h"
#include "gp2mod_pert.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CVAR2IN',0,ZHOOK_HANDLE)
CALL ALLOCATE_CTLVEC(YLVAZX)


WRITE(NULOUT,*) 'debug:CVAR2IN:we are in CVAR2IN'

YLVAZX = YDVAZX

!     3.    Apply B matrix (inverse). Result returned in SPA3JB and SPA2JB.  
!           -----------------------------------------------------------

! Initial condition

INGPBLKS = (NGPTOT+NPROMA-1)/NPROMA

ALLOCATE (ZGP3(NPROMA,NFLEVG*CVA_DATA%NVA3D,INGPBLKS))
ALLOCATE (ZGP2(NPROMA,CVA_DATA%NVA2D,INGPBLKS))

IF (YLVAZX%LINITCV) THEN
  CALL CVAR3IN(YRLAP,YRLEP,YLVAZX%initcv,JB_STRUCT%JB_DATA%SPJB,&
     & ZGP3,ZGP2,LJCNTBAL=LCNTBAL)
ELSE
  JB_STRUCT%JB_DATA%SPJB=0.0_JPRB
  CALL GSTATS(1445,0)
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(jf)
  DO jf=1,NFLEVG*CVA_DATA%NVA3D
    ZGP3(:,jf,:)=0.0_JPRB
  ENDDO
!$OMP END PARALLEL DO
  CALL GSTATS(1445,1)
  ZGP2=0.0_JPRB
ENDIF
CALL JBTOMODEL(JB_STRUCT%JB_DATA%SPJB,ZGP3,ZGP2)

DEALLOCATE (ZGP3)
DEALLOCATE (ZGP2)

! Model Error
IF (YLVAZX%nmoderr>0) THEN
  il=SPCTLMODERR%nspsizel
  DO jj=1,NDIM_MODERR
    ii=(jj-1)*il
    SPCTLMODERR=YLVAZX%MODERR(ii+1:ii+il)
    CALL SQRTQIN(SPCTLMODERR)
    CALL SPEC_SPLIT(SPCTLMODERR,SPMODERR(jj),SPGPMODERR)
    CALL SPEC2GRID(SPGPMODERR,GPMODERR(jj))
  ENDDO
ENDIF

WRITE(NULOUT,*) 'debug:CVAR2IN:NALPHA', YLVAZX%nalpha

IF (YLVAZX%nalpha>0) THEN
 il = ALPHA_CV%nspsizel
 ALPHA_CV = YLVAZX%ALPHA(1:il)
 INCRENS=0.0_JPRB
 CALL ENS_CONTRIB_TL(CVA_DATA,JB_STRUCT,ALPHA_CV,INCRENS,LSIMPLE)
 CALL GP2MOD_PERT(JB_STRUCT,INCRENS) 
ENDIF


! TOVS control variable

IF (YLVAZX%ltovscv) THEN
  DO jf=1,CVA_DATA%NVATOVV
    CALL GSTATS(1445,0)
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(js,ii)    
    DO js=1,NVATOVLEN
      ii=(jf-1)*NVATOVLEN+js
      IF (TOVSCVER(js,jf)/=RMDI) THEN
        TOVSCVX(js,jf)=YLVAZX%tovscv(ii) * TOVSCVER(js,jf)
      ELSE
        TOVSCVX(js,jf)=0.0_JPRB
      ENDIF
    ENDDO
!$OMP END PARALLEL DO
    CALL GSTATS(1445,1)
  ENDDO
ENDIF


! TS control variable

 
IF (YLVAZX%ltscv) THEN
  ii=0
  DO js=1,NOBNTV
    ii=ii+1
    IF (TSCVER/=RMDI) THEN
      TSCVX(js)=YLVAZX%tscv(ii) * TSCVER
    ELSE
      TSCVX(js)=0.0_JPRB
    ENDIF
  ENDDO
ENDIF


! MEAN WIND (LAM)

LL2DIMO = (NCONF/100 /= 1) .AND. (NCONF /= 801)

IF (YLVAZX%lam1d) THEN
  ii=0
  DO jf=1,CVA_DATA%NVA1D
    DO js=1,NFLEVL
      il=MYLEVS(js)
      ii=ii+1
      JB_STRUCT%JB_DATA%SPJB%SP1D(js,jf)= &
                    & YLVAZX%lamcv(ii) * JB_STRUCT%JB_DATA%TMEANUVER(il,jf)
    ENDDO
  ENDDO
ELSEIF (LELAM .AND. LL2DIMO) THEN
  JB_STRUCT%JB_DATA%SPJB%SP1D(:,:)=0.0_JPRB
ENDIF

! Parameters to be estimated

IF (LVARBC) THEN ! Obs bias parameters
  IF (NOBPARAM/=SIZE(YLVAZX%params)) &
   & CALL ABOR1('CVAR2IN: Parameter section of control variable wrong length')
  ibeg = 1
  DO jg = 1, NOBGROUP
    iend = ibeg + YVARBC(jg)%NPARAM - 1
    ib(jg)=ibeg
    ie(jg)=iend
    ibeg = iend + 1
  ENDDO
  CALL GSTATS(1445,0)
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(jg)
  DO jg = 1, NOBGROUP
    YVARBC(jg)%APARAMS = YLVAZX%params(ib(jg):ie(jg))
  ENDDO
!$OMP END PARALLEL DO
  CALL GSTATS(1445,1)
  CALL CVARBCIN
ENDIF

CALL DEALLOCATE_CTLVEC(YLVAZX)

IF (LHOOK) CALL DR_HOOK('CVAR2IN',1,ZHOOK_HANDLE)
END SUBROUTINE CVAR2IN
