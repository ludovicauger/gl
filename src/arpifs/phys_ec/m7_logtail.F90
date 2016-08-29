SUBROUTINE M7_LOGTAIL ( KIDIA, KFDIA , KLON   , KLEV , &
                      & PRDRY, PR    , PFRACN , PFRACM )

    ! *aero_logtail* calculates mass- and number-fraction larger than
    !                the radius pr for each mode of a superposition 
    !                of nmod log-normal aerosol distributions
    !
    ! Author:
    ! -------
    ! Philip Stier, MPI-MET                       2004
    !
    ! Method:
    ! -------

    !
    ! The calculation of the activated number fraction and mass fraction
    ! from the radius of activation is done by a transformation of the 
    ! log-normal distribution to the error function which is then computed
    ! using the routine m7_cumnor:
    !
    !                        / x                              _
    !                 N      |       1           1   ln(R)-ln(R)  2
    !    N(0,x) = ---------  |   --------  exp(- - ( ----------- )   ) d ln(R) 
    !             ln(sigma)  |   sqrt(2PI)       2    ln(sigma)
    !                        / 0 
    !                         
    !                         /tx                   2
    !                        |        1            t
    !           =     N      |     --------  exp(- - ) d t 
    !                        |     sqrt(2PI)       2 
    !                        /-inf
    ! 
    !    where:                   
    !
    !                        _
    !               ln(R)-ln(R)
    !    t      =   -----------
    !                ln(sigma)
    !
    !    and:
    !                        _
    !               ln(x)-ln(R)
    !    tx     =   -----------
    !                ln(sigma)

!------------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK    ,DR_HOOK

USE YO_AERO_M7 ,ONLY : NMOD, CMEDR2MMEDR, SIGMALN

!    USE mo_aero_mem, ONLY: rdry


    IMPLICIT NONE


    !--- Subroutine parameters:

INTEGER(KIND=JPIM),INTENT(IN) :: KIDIA, KFDIA, KLON, KLEV

REAL(KIND=JPRB),INTENT(IN)  :: PR(KLON ,KLEV,NMOD), PRDRY(KLON,KLEV,NMOD)

REAL(KIND=JPRB),INTENT(OUT) :: PFRACN(KLON ,KLEV,NMOD), PFRACM(KLON ,KLEV,NMOD)

    !--- Local variables:

INTEGER(KIND=JPIM) :: JL, JK, JMOD

REAL(KIND=JPRB)    :: ZTN, ZTM, ZDUMMY, ZEPS


#include "m7_cumnor.intfb.h"

REAL(KIND=JPRB) :: ZHOOK_HANDLE
!--------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('M7_LOGTAIL',0,ZHOOK_HANDLE)

    !--- 0) 

!!    zeps=EPSILON(1.0_JPRB)
!    zeps=TINY(1.0_JPRB)
    ZEPS=1.E-32_JPRB

    !--- 1) 

    DO JMOD=1, NMOD

!       rdry_p => rdry(jmod)%ptr
! rdry_p(krow) was changed top prdry(jmod)

       DO JK=1, KLEV
          DO JL=KIDIA,KFDIA

             IF (PR(JL,JK,JMOD) > ZEPS .AND. PRDRY(JL,JK,JMOD) > ZEPS) THEN

                !--- Transform number distribution to error function:

                ZTN=(LOG(PR(JL,JK,JMOD))-LOG(PRDRY(JL,JK,JMOD)))/SIGMALN(JMOD)

                !--- Transform mass distribution to error function:

                ZTM=(LOG(PR(JL,JK,JMOD))-LOG(PRDRY(JL,JK,JMOD)*CMEDR2MMEDR(JMOD)))/SIGMALN(JMOD)

                !--- Calculate the cumulative of the log-normal number distribution:

                CALL M7_CUMNOR(ZTN,ZDUMMY,PFRACN(JL,JK,JMOD))

                !--- Calculate the cumulative of the log-normal mass distribution:

                CALL M7_CUMNOR(ZTM,ZDUMMY,PFRACM(JL,JK,JMOD))

             ELSEIF (PR(JL,JK,JMOD) < ZEPS .AND. PRDRY(JL,JK,JMOD) > ZEPS) THEN

                PFRACN(JL,JK,JMOD)=1.0_JPRB
                PFRACM(JL,JK,JMOD)=1.0_JPRB

             ELSE

                PFRACN(JL,JK,JMOD)=0.0_JPRB
                PFRACM(JL,JK,JMOD)=0.0_JPRB

             ENDIF

          ENDDO !kproma
       ENDDO !klev
    ENDDO !nmod

!--------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('M7_LOGTAIL',1,ZHOOK_HANDLE)
END SUBROUTINE M7_LOGTAIL
