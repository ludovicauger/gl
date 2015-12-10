subroutine bgpert
USE PARKIND1, ONLY : JPIM,   JPRB
USE YOMHOOK,  ONLY : LHOOK,  DR_HOOK
USE YOMCT0,   ONLY : LELAM
USE YOMLUN  , ONLY : NULOUT
USE YOMVAR,   ONLY : NBGVECS, MBGVEC, NSIM4D,  LTWANA, DELTA 
USE YOMJG,    ONLY : JB_STRUCT! LSUBBG
USE YEMVARGP, ONLY : LPERTRELAX, GVARGP_PERT, EVAREPSILON, &
           & EXPVAR, NBZONVAR_EW, NBZONVAR_NS
USE YOMGEM,   ONLY : NGPTOT
USE YOMDIM    ,ONLY : NDGENL
USE YEMBDPERT, ONLY : DGNSTGP
USE YOMRANDOM_STREAMS, ONLY : YD_RANDOM_STREAM_SCAN2MTL
USE CONTROL_VECTORS
USE RANDOM_NUMBERS_MIX

IMPLICIT NONE

REAL(KIND=JPRB) :: ZHOOK_HANDLE
INTEGER(KIND=JPIM) :: ISEED, jmember,ii
INTEGER(KIND=JPIM) :: NBZONPERT_EW, NBZONPERT_NS
REAL(KIND=JPRB) :: EPERTEPSILON, EXPPERT
LOGICAL   :: LLSUBBG


REAL(KIND=JPRB) :: VALOUT_1(NDGENL,20,NBGVECS)
REAL(KIND=JPRB) :: VALOUT_2(NDGENL,20,NBGVECS)
REAL(KIND=JPRB) :: VALMEAN_1(NDGENL,20)
REAL(KIND=JPRB) :: VALMEAN_2(NDGENL,20)
REAL(KIND=JPRB) :: VALPERT_1(NDGENL,20,NBGVECS)
REAL(KIND=JPRB) :: VALPERT_2(NDGENL,20,NBGVECS)
INTEGER(KIND=JPIM) :: I1,J1

type(control_vector) :: YL_ZCHI

#include "chavarin.intfb.h"
#include "random_ctlvec.intfb.h"
#include "setran.intfb.h"
#include "stepo.intfb.h"
#include "ebndgp.intfb.h"
#include "suebdpert.intfb.h"
#include "deall_bdpert.intfb.h"
#include "create_pert.intfb.h"
#include "read_pert.intfb.h"
#include "gpnorm_gfl.intfb.h"
#include "spnorm.intfb.h"






IF (LHOOK) CALL DR_HOOK('BGPERT',0,ZHOOK_HANDLE)

VALMEAN_1(:,:) = 0.0_JPRB
VALMEAN_2(:,:) = 0.0_JPRB

!--- generate a date-dependent seed
CALL SETRAN (96753,KOUTSEED=ISEED)
LLSUBBG=JB_STRUCT%JB_DATA%LSUBBG
JB_STRUCT%JB_DATA%LSUBBG=.TRUE.
CALL SUEBDPERT
ALLOCATE(GVARGP_PERT(NGPTOT))
GVARGP_PERT(:)=0.0_JPRB
NBZONPERT_EW = 2*NBZONVAR_EW
NBZONPERT_NS = 2*NBZONVAR_NS
EXPPERT = EXPVAR
EPERTEPSILON = 0.0_JPRB
CALL EBNDGP(GVARGP_PERT,LPERTRELAX,NGPTOT,         &
                 & NBZONPERT_EW,NBZONPERT_NS,&
                 & EXPPERT,EPERTEPSILON)
 LTWANA=.TRUE.
 DO jmember=1,NBGVECS
 MBGVEC = jmember 
 NSIM4D = MBGVEC
!--- generate random vector in control space (and update ISEED)

    CALL GSTATS(1958,0)
    CALL ALLOCATE_CTLVEC(YL_ZCHI)

    CALL RANDOM_CTLVEC(YL_ZCHI,.TRUE.,.FALSE.,.FALSE.,.TRUE.,.FALSE.,.FALSE.,ISEED,DELTA)
    CALL GSTATS(1958,1)
    CALL CHAVARIN(YL_ZCHI)

    
    IF (LELAM) THEN
    CALL CREATE_PERT

   do I1 = 1, NDGENL
     do j1 = 1,20
       VALOUT_1(I1,J1,jmember) = DGNSTGP(I1,J1)
       VALMEAN_1(I1,J1) = VALMEAN_1(I1,J1) + VALOUT_1(I1,J1,jmember)
     enddo
    enddo 
    CALL READ_PERT
    do I1 = 1, NDGENL
     do j1 = 1,20
       VALOUT_2(I1,J1,jmember) = DGNSTGP(I1,J1)
       VALMEAN_2(I1,J1) = VALMEAN_2(I1,J1) + VALOUT_2(I1,J1,jmember)
     enddo
    enddo


    write(NULOUT,*) 'debug:bgpert:norms MEMBER ', jmember

    CALL SPNORM(0)
    CALL GPNORM_GFL

    write(NULOUT,*) 'debug:bgpert:norms_out'
    call flush(NULOUT)


    ENDIF
    WRITE(NULOUT,*) 'debug:bgpert:WRITE PERT', LTWANA, NSIM4D
    call STEPO("A00000000") 
    CALL INITIALIZE_RANDOM_NUMBERS(ISEED,yd_random_stream_scan2mtl)
    ISEED = ISEED +1
    CALL DEALLOCATE_CTLVEC(YL_ZCHI)

ENDDO

  do I1 = 1, NDGENL
     do j1 = 1,20
       VALMEAN_1(I1,J1) = VALMEAN_1(I1,J1)/float(NBGVECS)
       VALMEAN_2(I1,J1) = VALMEAN_2(I1,J1)/float(NBGVECS)
       do jmember = 1, NBGVECS
        VALPERT_1(I1,J1,jmember) = VALOUT_1(I1,J1,jmember)-VALMEAN_1(I1,J1) 
        VALPERT_2(I1,J1,jmember) = VALOUT_2(I1,J1,jmember)-VALMEAN_2(I1,J1)
 
       enddo 
     enddo
    enddo

 do jmember = 1, NBGVECS
  write(NULOUT,*) 'debug:bgpert:perturbations:LNPS:VALPERT_1', jmember, &
     & VALPERT_1(:,:,jmember)
  write(NULOUT,*) 'debug:bgpert:perturbations:LNPS:VALPERT_1', jmember, &
     & VALPERT_2(:,:,jmember)
 enddo

 
JB_STRUCT%JB_DATA%LSUBBG=LLSUBBG
LTWANA=.FALSE.
CALL DEALL_BDPERT

IF (LHOOK) CALL DR_HOOK('BGPERT',1,ZHOOK_HANDLE)
end subroutine bgpert
