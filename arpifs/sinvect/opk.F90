SUBROUTINE OPK(KDIM,PVAZIN,PVAZOUT)


#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : NCONF    ,NSTART   ,NSTOP    ,LOBS     ,&
            &LOBSC1   ,LOBSREF  ,LSIMOB   ,LELAM
USE YOMCT1   , ONLY : N1HIS
USE YOMCVA   , ONLY : NVAFRE   ,NVADIM   ,SCALP    ,SCALPSQRT
USE YOMVAR   , ONLY : NSIM4D
USE YOMLCZ   , ONLY : NLANCOUNT,NLANTYPE ,NWTRMIN0 ,NWTRMAX0 ,&
            &NWTRMIN1 ,NWTRMAX1 ,LANCZOS  ,LOCNORM  ,LSPTRLC0 ,&
            &LSPTRLC1 ,LNEWNORMT0,LFORCE  ,LFORCEWR
USE YOMCT2   , ONLY : NSTAR2   ,NSTOP2   ,NSTP
USE YOMCT3   , ONLY : NSTEP
USE YOMJG    , ONLY : LSUBFG
USE YOMVRTL  , ONLY : L131TL   ,LOBSTL
USE YOMSKF   , ONLY : LSKF
USE YOMSP    , ONLY : SPQ,SPSP
USE YOMCAIN
USE YOM_LCZTOIFS
USE YOM_DISTRIBUTED_VECTORS
USE SUB_SCAAS
USE YEMCT0   , ONLY : NECRIPL  ,NECOTL   ,NECOAD
USE YEM_LCZTOALD

#ifdef DOC

!**** *OPK* - Computes resultant control vector for linear operator

!     Purpose.
!     --------
!           For input vector gives the result of tangent linear,adjoint,
!        or combination of these operators acting on the input vector.

!**   Interface.
!     ----------
!        *CALL* *OPK(KDIM,PVAZIN,PVAZOUT)

!        Explicit arguments :
!        --------------------
!        KDIM   : dimension of the problem
!        PVAZIN : input variable  (DO NOT MODIFY in the sub)
!        PVAZOUT: output variable

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!        CAININ, CMACTL, CAINAD, CMACAD, CAIN, CNT3TL, CNT3AD,
!        (E)CHNORMTL,(E)CHNORMAD,(E)SPTRLCZTL,(E)SPTRLCZAD,

!     Reference.
!     ----------
!        ECMWF research department documentation of the IFS

!     Author.
!     -------
!        Joseph Tribbia & Roberto Buizza    *ECMWF*

!     Modifications.
!     --------------
!        Original : 92-02-25
!        Roberto Buizza : 93-10-25 Covariance matrix constraint when
!                                  computing optimal perturbations
!        Roberto Buizza : 96-02-15 New op to re-define norm at t0
!        Jan Barkmeijer : 96-10-21 option to run in control space
!        Mike Fisher    : 97-12-03 spectral SCALP for NLANTYPE=5,6,8,9
!        Jan Barkmeijer : 00-11-06 option LFORCE to compute forcing SVs
!        Claude Fischer : 02-09-11 merge Aladin LAM with global IFS version
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KDIM


!     ------------------------------------------------------------------
REAL_B :: ZVAZX(KDIM), ZVAZG(KDIM), PVAZIN(KDIM), PVAZOUT(KDIM)
TYPE (distributed_vector) :: ZVAZY,ZVAZH
REAL_B :: ZWEIGHTS(KDIM),ZZERO(KDIM)

!     LOCAL INTEGER SCALARS
INTEGER_M :: ILANTYPE, ITYPE, JN

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLSKF

!     LOCAL REAL SCALARS
REAL_B :: Z, ZFACT, ZNORMV0, ZNORMV0LAN, ZNORMV1, ZNORMV2,&
          &ZNORMV3, ZNORMV4, ZNORMV5, ZNORMV6, ZNORMV6LAN, &
          &ZNORMV7, ZPI, ZTHETA1, ZTHETA2, ZTHETA3, &
          &ZTHETA4

!     ------------------------------------------------------------------

!*    0. Variable initialization

ZNORMV0LAN=9999._JPRB
ZNORMV0=9999._JPRB
ZNORMV1=9999._JPRB
ZNORMV7=9999._JPRB
ZNORMV2=9999._JPRB
ZNORMV3=9999._JPRB
ZNORMV4=9999._JPRB
ZNORMV5=9999._JPRB
ZNORMV6=9999._JPRB
ZNORMV6LAN=9999._JPRB
ZTHETA1=9999._JPRB
ZTHETA2=9999._JPRB
ZTHETA3=9999._JPRB
ZTHETA4=9999._JPRB
!     ------------------------------------------------------------------

!*    1. Define the OPK operator for the Lanczos algorithm
!     ----------------------------------------------


ZPI=_TWO_*ASIN(_ONE_)
ZFACT=180._JPRB/ZPI

!     In case where no specific treatment of the lateral boundaries
!     is foreseen, either in TL or AD model,
!     force coupling at t0 (coupling at t+dt is then inconsistent)

IF (NECOTL == 0.OR.NECOAD == 0) THEN
  NECRIPL=0
ENDIF

!     Update Lanczos counter

NLANCOUNT=NLANCOUNT+1
WRITE(NULOUT,'('' >> Sub OPK << '')')
WRITE(NULOUT,'('' - Lan counter= '',I5,'' - Int type= '',&
      &I2)') NLANCOUNT,NLANTYPE

!     ------------------------------------------------------------------
IF(NLANTYPE == 1) THEN
!     ------------------------------------------------------------------

!     NLANTYPE=1: linear and adjoint integration with
!                 - local projection operator
!                 - initial spectral truncation
!                 - final spectral truncation

!     Solve the eigenvalue problem of the operator:
!     E(-1/2).CN0*.S0*.L*.T*.S1*.E.S1.T.L.S0.CN0.E(-1/2)=
!     = E(1/2).E(-1).CN0*.S0*.L*.T*.S1*.E.S1.T.L.S0.CN0.E(-1/2)

!     - coordinate transformation from variables normalized with respect
!       to the canonical Euclidean product (as in the Lanczos code), to
!       variables normalized with respect to the SCALP norm ( as in IFS)
!       [ E(-1/2) ]
!     - canonical injection
!     - re-definition of norm at t0 [ CN0 ]
!     - spectral truncation [ S0 ]
!     - linear integration [ L ]
!     - gg localization [ T ]
!     - spectral truncation [ S1 ]
!     - inv of canonical inj
!     - adjoint of the inverse of the canonical injection [ E ]
!     - adj of spectral truncation [ S1* ]
!     - adj of gg localization [ T* ]
!     - adj of linear integration [ L* ]
!     - adj of spectral truncation [ S0* ]
!     - adj of re-definition of norm at t0 [ CN0* ]
!     - adj of can inj [ E(-1) ]
!     - inverse of coord transformation [ E(1/2) ]

!     - norm control

  ZNORMV0LAN=_ZERO_
  DO JN=1,KDIM
    ZNORMV0LAN=ZNORMV0LAN+PVAZIN(JN)*PVAZIN(JN)
  ENDDO

!     - from pseudo-variables to IFS-variables in complex space

  DO JN=1,KDIM
    IF(SCALPSQRT(JN) == 0) THEN
      Z=_ZERO_
    ELSE
      Z=_ONE_/SCALPSQRT(JN)
    ENDIF
    ZVAZX(JN)=PVAZIN(JN)*Z
  ENDDO

!     - norm control

  CALL SCAAS(KDIM,ZVAZX,ZVAZX,ZNORMV0)

!     - canonical inject

  CALL CAIN (ZVAZX)

!     - re-definition of norm at t0 

  IF (LNEWNORMT0) THEN
    CALL CAININ (ZVAZX)
    IF (.NOT.LELAM) THEN
      CALL CHNORMTL(ZVAZX,ZVAZG)
    ELSE
      CALL ECHNORMTL(ZVAZX,ZVAZG)
    ENDIF
    CALL CAIN (ZVAZG)
  ENDIF

!     - spectral truncation

  IF (LSPTRLC0) THEN
    CALL CAININ (ZVAZX)
    IF (.NOT.LELAM) THEN
      CALL SPTRLCZTL(ZVAZX,ZVAZG,NWTRMIN0,NWTRMAX0)
    ELSE
      CALL ESPTRLCZTL(ZVAZX,ZVAZG,NWTRMIN0,NWTRMAX0)
    ENDIF
    CALL CAIN (ZVAZG)

!     - norm control

    CALL SCAAS(KDIM,ZVAZG,ZVAZG,ZNORMV7)
  ENDIF

!     - tendency forcing

  IF (LFORCE) THEN
    LFORCEWR=.TRUE.
    CALL LCNORTL
    LFORCEWR=.FALSE.
    ZZERO(:)=_ZERO_
    CALL CAIN(ZZERO)
  ENDIF
  

!     - linear integration

  N1HIS=0
  CALL CNT3TL
  N1HIS=1

!     - norm control

  CALL CAININ (ZVAZG)
  CALL SCAAS(KDIM,ZVAZG,ZVAZG,ZNORMV2)

!     - call operator to localize the output field into a defined area
!       in gg space

  IF(LOCNORM) THEN
    CALL LCNORTL

!     - norm control

    CALL CAININ (ZVAZG)
    CALL SCAAS(KDIM,ZVAZG,ZVAZG,ZNORMV3)
  ENDIF

!     - spectral truncation

  IF (LSPTRLC1) THEN
    CALL CAININ (ZVAZX)
    IF (.NOT.LELAM) THEN
      CALL SPTRLCZTL(ZVAZX,ZVAZG,NWTRMIN1,NWTRMAX1)
    ELSE
      CALL ESPTRLCZTL(ZVAZX,ZVAZG,NWTRMIN1,NWTRMAX1)
    ENDIF
    CALL CAIN (ZVAZG)

!     - norm control

    CALL SCAAS(KDIM,ZVAZG,ZVAZG,ZNORMV4)
  ENDIF

!     - inv of canonical inj

  CALL CAININ (ZVAZG)

!     - norm control

  CALL SCAAS(KDIM,ZVAZG,ZVAZG,ZNORMV5)

!     - adj of inverse of canonical injection

  CALL CAININAD (ZVAZG)

!     - adj of spectral truncation

  IF(LSPTRLC1) THEN
    CALL CAININ (ZVAZX)
    IF (.NOT.LELAM) THEN
      CALL SPTRLCZAD(ZVAZX,ZVAZG,NWTRMIN1,NWTRMAX1)
    ELSE
      CALL ESPTRLCZAD(ZVAZX,ZVAZG,NWTRMIN1,NWTRMAX1)
    ENDIF
    CALL CAIN (ZVAZG)
  ENDIF

!     - adj of localization operator

  IF(LOCNORM) CALL LCNORAD

!     - adj of linear integration

  N1HIS=0
  CALL CNT3AD
  N1HIS=1

!     - adj of spectral truncation

  IF(LSPTRLC0) THEN
    CALL CAININ (ZVAZX)
    IF (.NOT.LELAM) THEN
      CALL SPTRLCZAD(ZVAZX,ZVAZG,NWTRMIN0,NWTRMAX0)
    ELSE
      CALL ESPTRLCZAD(ZVAZX,ZVAZG,NWTRMIN0,NWTRMAX0)
    ENDIF
    CALL CAIN (ZVAZG)
  ENDIF

!     - adj of re-definition of norm at t0 

  IF (LNEWNORMT0) THEN
    CALL CAININ (ZVAZX)
    IF (.NOT.LELAM) THEN
      CALL CHNORMAD(ZVAZX,ZVAZG)
    ELSE
      CALL ECHNORMAD(ZVAZX,ZVAZG)
    ENDIF
    CALL CAIN (ZVAZG)
  ENDIF

!     - adj of canonical injection

  DO JN=1,KDIM
    ZVAZG(JN)=_ZERO_
  ENDDO
  CALL CAINAD (ZVAZG)

!     - norm control

  CALL SCAAS(KDIM,ZVAZG,ZVAZG,ZNORMV6)

!     - from IFS-variables to pseudo-variables

  DO JN=1,KDIM
    PVAZOUT(JN)=ZVAZG(JN)*SCALPSQRT(JN)
  ENDDO

!     - norm control

  ZNORMV6LAN=_ZERO_
  DO JN=1,KDIM
    ZNORMV6LAN=ZNORMV6LAN+PVAZOUT(JN)*PVAZOUT(JN)
  ENDDO

!     - output the norm control

  WRITE(NULOUT,'('' >> Sub OPK <<'')')
  WRITE(NULOUT,'('' Norm2 V Lanczos: |V|2lan=<V;V> '')')
  WRITE(NULOUT,'('' Norm2 V: |V|2=<V;SCALP*V> '')')
!     WRITE(NULOUT,'('' Angle THETA between V1 and V2: '')')
!     WRITE(NULOUT,'(''   THETA=ACOS( <V1;SCALP*V2>/(|V1|*|V2|) )'')')
  WRITE(NULOUT,'('' V0: input vector '')')
  WRITE(NULOUT,'('' V7: vector after SPTRLCZTL (t=0) '')')
  WRITE(NULOUT,'('' V2: vector after CNT3TL'')')
  WRITE(NULOUT,'('' V3: vector after LOCNORTL '')')
  WRITE(NULOUT,'('' V4: vector after SPTRLCZTL (t=end) '')')
  WRITE(NULOUT,'('' V5: vector before adj int '')')
  WRITE(NULOUT,'('' V6: output vector '')')
!     WRITE(NULOUT,'('' THETA1: angle between V1 and V0 '')')
!     WRITE(NULOUT,'('' THETA2: angle between V2 and V0 '')')
!     WRITE(NULOUT,'('' THETA3: angle between V3 and V0 '')')
!     WRITE(NULOUT,'('' THETA4: angle between V3 and V1 '')')
  WRITE(NULOUT,'(''     |V0|2lan= '',E26.20)') ZNORMV0LAN
  WRITE(NULOUT,'(''     |V0|2= '',E26.20)') ZNORMV0
  WRITE(NULOUT,'(''     |V7|2= '',E26.20)') ZNORMV7
  WRITE(NULOUT,'(''     |V2|2= '',E26.20)') ZNORMV2
  WRITE(NULOUT,'(''     |V3|2= '',E26.20)') ZNORMV3
  WRITE(NULOUT,'(''     |V4|2= '',E26.20)') ZNORMV4
  WRITE(NULOUT,'(''     |V5|2= '',E26.20)') ZNORMV5
  WRITE(NULOUT,'(''     |V6|2= '',E26.20)') ZNORMV6
  WRITE(NULOUT,'(''     |V6|2lan= '',E26.20)') ZNORMV6LAN
!     WRITE(NULOUT,'(''         THETA1= '',E26.20)') ZTHETA1
!     WRITE(NULOUT,'(''         THETA2= '',E26.20)') ZTHETA2
!     WRITE(NULOUT,'(''         THETA3= '',E26.20)') ZTHETA3
!     WRITE(NULOUT,'(''         THETA4= '',E26.20)') ZTHETA4

!     ------------------------------------------------------------------
ELSEIF(NLANTYPE == 2) THEN
!     ------------------------------------------------------------------

!     - NLANTYPE=2: linear and adjoint integration with covariance matrix
!                   constraint with
!                 - local projection operator
!                 - initial spectral truncation
!                 - final spectral truncation

!     Solve the eigenvalue problem of the operator:
!     R(-1/2).V*.S0*.L*.T*.S1*.E.S1.T.L.S0.V.R(-1/2)

!     - coord trans from real to complex [ R(-1/2) ]
!     - canonical injection
!     - spectral truncation [ S0 ]
!     - coordinate transformation using covariance matrix [ V ]
!     - linear integration [ L ]
!     - gg localization [ T ]
!     - spectral truncation [ S1 ]
!     - inverse of can inj
!     - adjoint of the inverse of the canonical injection [ E ]
!     - adj of spectral truncation [ S1* ]
!     - adj of gg localization [ T* ]
!     - adj of linear integration [ L* ]
!     - adj of coordinate transformation [ V* ]
!     - adj of spectral truncation [ S0* ]
!     - inverse of canonical injection
!     - adj of coord trans from real to complex [ R(-1/2) ]

!     - norm control

  ZNORMV0LAN=_ZERO_
  DO JN=1,KDIM
    ZNORMV0LAN=ZNORMV0LAN+PVAZIN(JN)*PVAZIN(JN)
  ENDDO

!     - coord tranf from real to complex

  ITYPE=1
  IF (.NOT.LELAM) THEN
    CALL LCZTOIFS (ITYPE,PVAZIN,ZVAZX)
  ELSE
    CALL LCZTOALD (ITYPE,PVAZIN,ZVAZX)
  ENDIF

!     - canonical inject

  CALL CAIN (ZVAZX)

!     - coordinate transformation form the variables defined in the space
!       where the pdf is isotropic, to model variables

  CALL CVARU3I
  IF (.NOT.LELAM) THEN
    CALL CVARU2I
  ELSE
    CALL ECVARU2I
  ENDIF

!     - norm control

  CALL CAININ (ZVAZX)
  CALL SCAAS (KDIM,ZVAZX,ZVAZX,ZNORMV1)

!     - spectral truncation

  IF (LSPTRLC0) THEN
    CALL CAININ (ZVAZX)
    IF (.NOT.LELAM) THEN
      CALL SPTRLCZTL(ZVAZX,ZVAZG,NWTRMIN0,NWTRMAX0)
    ELSE
      CALL ESPTRLCZTL(ZVAZX,ZVAZG,NWTRMIN0,NWTRMAX0)
    ENDIF
    CALL CAIN (ZVAZG)

!     - norm control

    CALL SCAAS(KDIM,ZVAZG,ZVAZG,ZNORMV7)
  ENDIF

!     - linear integration

  N1HIS=0
  CALL CNT3TL
  N1HIS=1

!     - norm control

  CALL CAININ (ZVAZX)
  CALL SCAAS(KDIM,ZVAZX,ZVAZX,ZNORMV2)

!     - call operator to localize the output field into a defined area
!       in gg space

  IF(LOCNORM) THEN
    CALL LCNORTL

!     - norm control

    CALL CAININ (ZVAZG)
    CALL SCAAS(KDIM,ZVAZG,ZVAZG,ZNORMV3)
  ENDIF

!     - spectral truncation

  IF (LSPTRLC1) THEN
    CALL CAININ (ZVAZX)
    IF (.NOT.LELAM) THEN
      CALL SPTRLCZTL(ZVAZX,ZVAZG,NWTRMIN1,NWTRMAX1)
    ELSE
      CALL ESPTRLCZTL(ZVAZX,ZVAZG,NWTRMIN1,NWTRMAX1)
    ENDIF
    CALL CAIN (ZVAZG)

!     - norm control

    CALL SCAAS(KDIM,ZVAZG,ZVAZG,ZNORMV4)
  ENDIF

!     - inv of canonical inj

  CALL CAININ (ZVAZG)

!     - norm control

  CALL SCAAS(KDIM,ZVAZG,ZVAZG,ZNORMV5)

!     - adj of canonical injection

  CALL CAININAD (ZVAZG)

!     - adj of spectral truncation

  IF(LSPTRLC1) THEN
    CALL CAININ (ZVAZX)
    IF (.NOT.LELAM) THEN
      CALL SPTRLCZAD(ZVAZX,ZVAZG,NWTRMIN1,NWTRMAX1)
    ELSE
      CALL ESPTRLCZAD(ZVAZX,ZVAZG,NWTRMIN1,NWTRMAX1)
    ENDIF
    CALL CAIN (ZVAZG)
  ENDIF

!     - adj of localization operator

  IF(LOCNORM) CALL LCNORAD

!     - adj of linear integration

  N1HIS=0
  CALL CNT3AD
  N1HIS=1
!        DO 231 JN=1,KDIM
!        ZVAZG(JN)=0.
!231     CONTINUE

!     - adj of spectral truncation

  IF(LSPTRLC0) THEN
    CALL CAININ (ZVAZX)
    IF (.NOT.LELAM) THEN
      CALL SPTRLCZAD(ZVAZX,ZVAZG,NWTRMIN0,NWTRMAX0)
    ELSE
      CALL ESPTRLCZAD(ZVAZX,ZVAZG,NWTRMIN0,NWTRMAX0)
    ENDIF
    CALL CAIN (ZVAZG)
  ENDIF

!     - adj of coordinate transf

  IF (.NOT.LELAM) THEN
    CALL CVARU2IAD
  ELSE
    CALL ECVARU2IAD
  ENDIF
  CALL CVARU3IAD

!     - inv of canonical injection

  CALL CAININ (ZVAZX)

!     - adj of coord tranf from real to complex

  ITYPE=1
  IF (.NOT.LELAM) THEN
    CALL LCZTOIFS (ITYPE,ZVAZX,PVAZOUT)
  ELSE
    CALL LCZTOALD (ITYPE,ZVAZX,PVAZOUT)
  ENDIF

!     - norm control

  ZNORMV6LAN=_ZERO_
  DO JN=1,KDIM
    ZNORMV6LAN=ZNORMV6LAN+PVAZOUT(JN)*PVAZOUT(JN)
  ENDDO

!     - Output the norm control

  WRITE(NULOUT,'('' >> Sub OPK <<'')')
  WRITE(NULOUT,'('' Norm2 V Lanczos: |V|2lan=<V;V> '')')
  WRITE(NULOUT,'('' Norm2 V: |V|2=<V;SCALP*V> '')')
!     WRITE(NULOUT,'('' Angle THETA between V1 and V2: '')')
!     WRITE(NULOUT,'(''   THETA=ACOS( <V1;SCALP*V2>/(|V1|*|V2|) )'')')
  WRITE(NULOUT,'('' V0: input vector '')')
  WRITE(NULOUT,'('' V1: vector after coord transf'')')
  WRITE(NULOUT,'('' V7: vector after SPTRLCZTL (t=0) '')')
  WRITE(NULOUT,'('' V2: vector after CNT3TL '')')
  WRITE(NULOUT,'('' V3: vector after LOCNORTL '')')
  WRITE(NULOUT,'('' V4: vector after SPTRLCZTL (t=end) '')')
  WRITE(NULOUT,'('' V5: vector before adj int '')')
  WRITE(NULOUT,'('' V6: output vector '')')
!     WRITE(NULOUT,'('' THETA1: angle between V1 and V0 '')')
!     WRITE(NULOUT,'('' THETA2: angle between V2 and V0 '')')
!     WRITE(NULOUT,'('' THETA3: angle between V3 and V0 '')')
!     WRITE(NULOUT,'('' THETA4: angle between V3 and V1 '')')
  WRITE(NULOUT,'(''     |V0|2lan= '',E26.20)') ZNORMV0LAN
  WRITE(NULOUT,'(''     |V1|2= '',E26.20)') ZNORMV1
  WRITE(NULOUT,'(''     |V7|2= '',E26.20)') ZNORMV7
  WRITE(NULOUT,'(''     |V2|2= '',E26.20)') ZNORMV2
  WRITE(NULOUT,'(''     |V3|2= '',E26.20)') ZNORMV3
  WRITE(NULOUT,'(''     |V4|2= '',E26.20)') ZNORMV4
  WRITE(NULOUT,'(''     |V5|2= '',E26.20)') ZNORMV5
  WRITE(NULOUT,'(''     |V6|2lan= '',E26.20)') ZNORMV6LAN
!     WRITE(NULOUT,'(''         THETA1= '',E26.20)') ZTHETA1
!     WRITE(NULOUT,'(''         THETA2= '',E26.20)') ZTHETA2
!     WRITE(NULOUT,'(''         THETA3= '',E26.20)') ZTHETA3
!     WRITE(NULOUT,'(''         THETA4= '',E26.20)') ZTHETA4

!     ------------------------------------------------------------------
ELSEIF(NLANTYPE == 3) THEN
!     ------------------------------------------------------------------

!     - NLANTYPE=3: covariance matrix eigenvectors with
!                 - local projection operator
!                 - initial spectral truncation
!                 - final spectral truncation

!     Solve the eigenvalue problem of the operator:
!     R(-1/2).V*.S0*.T*.S1*.E.S1.T.S0.V.R(-1/2)

!     - coord transf from real to complex [ R(-1/2) ]
!     - canonical injection
!     - coordinate transformation [ V ]
!     - spectr trunc [ S0 ]
!     - gg localization [ T ]
!     - spectr trunc [ S1 ]
!     - inverse of can inj
!     - adjoint of the inverse of the canonical injection [ E ]
!     - adj of spectr trunc [ S1* ]
!     - adj of gg localization [ T* ]
!     - adj of spectr trunc [ S0* ]
!     - adj of coordinate transformation [ V* ]
!     - inverse of can inj
!     - adj of coord transf from real to complex [ R(-1/2) ]

!     - norm control

  ZNORMV0LAN=_ZERO_
  DO JN=1,KDIM
    ZNORMV0LAN=ZNORMV0LAN+PVAZIN(JN)*PVAZIN(JN)
  ENDDO

!     - coord tranf from real to complex

  ITYPE=1
  IF (.NOT.LELAM) THEN
    CALL LCZTOIFS (ITYPE,PVAZIN,ZVAZX)
  ELSE
    CALL LCZTOALD (ITYPE,PVAZIN,ZVAZX)
  ENDIF

!     - canonical inject

  CALL CAIN (ZVAZX)

!     - coordinate transformation form the variables defined in the space
!       where the pdf is isotropic, to model variables

  CALL CVARU3I
  IF (.NOT.LELAM) THEN
    CALL CVARU2I
  ELSE
    CALL ECVARU2I
  ENDIF

!     - norm control

  CALL CAININ (ZVAZX)
  CALL SCAAS (KDIM,ZVAZX,ZVAZX,ZNORMV1)

!     - spectral truncation

  IF (LSPTRLC0) THEN
    CALL CAININ (ZVAZX)
    IF (.NOT.LELAM) THEN
      CALL SPTRLCZTL(ZVAZX,ZVAZG,NWTRMIN0,NWTRMAX0)
    ELSE
      CALL ESPTRLCZTL(ZVAZX,ZVAZG,NWTRMIN0,NWTRMAX0)
    ENDIF
    CALL CAIN (ZVAZG)

!     - norm control

    CALL SCAAS(KDIM,ZVAZG,ZVAZG,ZNORMV7)
  ENDIF

!     - call operator to localize the output field into a defined area
!       in gg space

  IF(LOCNORM) THEN
    CALL LCNORTL

!     - norm control

    CALL CAININ (ZVAZG)
    CALL SCAAS(KDIM,ZVAZG,ZVAZG,ZNORMV3)
  ENDIF

!     - spectral truncation

  IF (LSPTRLC1) THEN
    CALL CAININ (ZVAZX)
    IF (.NOT.LELAM) THEN
      CALL SPTRLCZTL(ZVAZX,ZVAZG,NWTRMIN1,NWTRMAX1)
    ELSE
      CALL ESPTRLCZTL(ZVAZX,ZVAZG,NWTRMIN1,NWTRMAX1)
    ENDIF
    CALL CAIN (ZVAZG)

!     - norm control

    CALL SCAAS(KDIM,ZVAZG,ZVAZG,ZNORMV4)
  ENDIF

!     - inv of canonical inj

  CALL CAININ (ZVAZG)

!     - norm control

  CALL SCAAS(KDIM,ZVAZG,ZVAZG,ZNORMV5)

!     - adj of canonical injection

  CALL CAININAD (ZVAZG)

!     - adj of spectral truncation

  IF(LSPTRLC1) THEN
    CALL CAININ (ZVAZX)
    IF (.NOT.LELAM) THEN
      CALL SPTRLCZAD(ZVAZX,ZVAZG,NWTRMIN1,NWTRMAX1)
    ELSE
      CALL ESPTRLCZAD(ZVAZX,ZVAZG,NWTRMIN1,NWTRMAX1)
    ENDIF
    CALL CAIN (ZVAZG)
  ENDIF

!     - adj of localization operator

  IF(LOCNORM) CALL LCNORAD

!     - adj of spectral truncation

  IF(LSPTRLC0) THEN
    CALL CAININ (ZVAZX)
    IF (.NOT.LELAM) THEN
      CALL SPTRLCZAD(ZVAZX,ZVAZG,NWTRMIN0,NWTRMAX0)
    ELSE
      CALL ESPTRLCZAD(ZVAZX,ZVAZG,NWTRMIN0,NWTRMAX0)
    ENDIF
    CALL CAIN (ZVAZG)
  ENDIF

!     - adj of coordinate transf

  IF (.NOT.LELAM) THEN
    CALL CVARU2IAD
  ELSE
    CALL ECVARU2IAD
  ENDIF
  CALL CVARU3IAD

!     - inv of canonical injection

  CALL CAININ (ZVAZX)

!     - adj of coord tranf from real to complex

  ITYPE=1
  IF (.NOT.LELAM) THEN
    CALL LCZTOIFS (ITYPE,ZVAZX,PVAZOUT)
  ELSE
    CALL LCZTOALD (ITYPE,ZVAZX,PVAZOUT)
  ENDIF

!     - norm control

  ZNORMV6LAN=_ZERO_
  DO JN=1,KDIM
    ZNORMV6LAN=ZNORMV6LAN+PVAZOUT(JN)*PVAZOUT(JN)
  ENDDO

!     - Output the norm control

  WRITE(NULOUT,'('' >> Sub OPK <<'')')
  WRITE(NULOUT,'('' Norm2 V Lanczos: |V|2lan=<V;V> '')')
  WRITE(NULOUT,'('' Norm2 V: |V|2=<V;SCALP*V> '')')
!     WRITE(NULOUT,'('' Angle THETA between V1 and V2: '')')
!     WRITE(NULOUT,'(''   THETA=ACOS( <V1;SCALP*V2>/(|V1|*|V2|) )'')')
  WRITE(NULOUT,'('' V0: input vector '')')
  WRITE(NULOUT,'('' V1: vector after coord trans'')')
  WRITE(NULOUT,'('' V7: vector after SPTRLCZTL (t=0) '')')
  WRITE(NULOUT,'('' V3: vector after LOCNORTL '')')
  WRITE(NULOUT,'('' V4: vector after SPTRLCZTL (t=end) '')')
  WRITE(NULOUT,'('' V5: vector before adj int '')')
  WRITE(NULOUT,'('' V6: output vector '')')
!     WRITE(NULOUT,'('' THETA1: angle between V1 and V0 '')')
!     WRITE(NULOUT,'('' THETA2: angle between V2 and V0 '')')
!     WRITE(NULOUT,'('' THETA3: angle between V3 and V0 '')')
!     WRITE(NULOUT,'('' THETA4: angle between V3 and V1 '')')
  WRITE(NULOUT,'(''     |V0|2lan= '',E26.20)') ZNORMV0LAN
  WRITE(NULOUT,'(''     |V1|2= '',E26.20)') ZNORMV1
  WRITE(NULOUT,'(''     |V7|2= '',E26.20)') ZNORMV7
  WRITE(NULOUT,'(''     |V3|2= '',E26.20)') ZNORMV3
  WRITE(NULOUT,'(''     |V4|2= '',E26.20)') ZNORMV4
  WRITE(NULOUT,'(''     |V5|2= '',E26.20)') ZNORMV5
  WRITE(NULOUT,'(''     |V6|2lan= '',E26.20)') ZNORMV6LAN
!     WRITE(NULOUT,'(''         THETA1= '',E26.20)') ZTHETA1
!     WRITE(NULOUT,'(''         THETA2= '',E26.20)') ZTHETA2
!     WRITE(NULOUT,'(''         THETA3= '',E26.20)') ZTHETA3
!     WRITE(NULOUT,'(''         THETA4= '',E26.20)') ZTHETA4

!     ------------------------------------------------------------------

!     ------------------------------------------------------------------
ELSEIF(NLANTYPE == 4) THEN
!     ------------------------------------------------------------------

!     NLANTYPE=4: adaption of nlantype=1 to run in NCONF=131
!                 - linear and adjoint integration with
!                 - local projection operator
!                 - initial spectral truncation
!                 - final spectral truncation

!     Solve the eigenvalue problem of the operator:
!     E(-1/2).S0*.L*.T*.S1*.E.S1.T.L.S0.E(-1/2)=
!     = E(1/2).E(-1).S0*.L*.T*.S1*.E.S1.T.L.S0.E(-1/2)

!     - coordinate transformation from variables normalized with respect
!       to the canonical Euclidean product (as in the Lanczos code), to
!       variables normalized with respect to the SCALP norm ( as in IFS)
!       [ E(-1/2) ]
!     - canonical injection
!     - spectral truncation [ S0 ]
!     - linear integration [ L ]
!     - gg localization [ T ]
!     - spectral truncation [ S1 ]
!     - inv of canonical inj
!     - adjoint of the inverse of the canonical injection [ E ]
!     - adj of spectral truncation [ S1* ]
!     - adj of gg localization [ T* ]
!     - adj of linear integration [ L* ]
!     - adj of spectral truncation [ S0* ]
!     - adj of can inj [ E(-1) ]
!     - inverse of coord transformation [ E(1/2) ]

!     - norm control



! setting in 601


  L131TL=.FALSE.
  LOBSTL=.FALSE.
  LSIMOB=.TRUE.
  LOBS=.FALSE.

! needed for nstar2 & nstop2 & nstp

  CALL SU2YOM

  WRITE(NULOUT,*) 'NSTOP,NSTART,NSTP,NSTEP,NSTAR2,NSTOP2 =',&
   &NSTOP,NSTART,NSTP,NSTEP,NSTAR2,NSTOP2

  NCONF=601
  IF (.NOT.LELAM) THEN
    CALL SUSCAL
  ELSE
    CALL SUESCAL
  ENDIF

!----------------------------------------------------

  ZNORMV0LAN=_ZERO_
  DO JN=1,KDIM
    ZNORMV0LAN=ZNORMV0LAN+PVAZIN(JN)*PVAZIN(JN)
  ENDDO

!     - from pseudo-variables to IFS-variables in complex space

  DO JN=1,KDIM
    IF(SCALPSQRT(JN) == 0) THEN
      Z=_ZERO_
    ELSE
      Z=_ONE_/SCALPSQRT(JN)
    ENDIF
    ZVAZX(JN)=PVAZIN(JN)*Z
  ENDDO

!     - norm control

  CALL SCAAS(KDIM,ZVAZX,ZVAZX,ZNORMV0)

!     - canonical inject

  CALL CAIN (ZVAZX)

!     - re-definition of norm at t0 

  IF (LNEWNORMT0) THEN
    CALL CAININ (ZVAZX)
    IF (.NOT.LELAM) THEN
      CALL CHNORMTL(ZVAZX,ZVAZG)
    ELSE
      CALL ECHNORMTL(ZVAZX,ZVAZG)
    ENDIF
    CALL CAIN (ZVAZG)
  ENDIF

!     - spectral truncation

  IF (LSPTRLC0) THEN
    CALL CAININ (ZVAZX)
    IF (.NOT.LELAM) THEN
      CALL SPTRLCZTL(ZVAZX,ZVAZG,NWTRMIN0,NWTRMAX0)
    ELSE
      CALL ESPTRLCZTL(ZVAZX,ZVAZG,NWTRMIN0,NWTRMAX0)
    ENDIF
    CALL CAIN (ZVAZG)

!     - norm control

    CALL SCAAS(KDIM,ZVAZG,ZVAZG,ZNORMV7)
  ENDIF

!     - linear integration

  N1HIS=0
  CALL CNT3TL
  N1HIS=1

!     - norm control

  CALL CAININ (ZVAZG)
  CALL SCAAS(KDIM,ZVAZG,ZVAZG,ZNORMV2)

!     - call operator to localize the output field into a defined area
!       in gg space

  IF(LOCNORM) THEN
    CALL LCNORTL

!     - norm control

    CALL CAININ (ZVAZG)
    CALL SCAAS(KDIM,ZVAZG,ZVAZG,ZNORMV3)
  ENDIF

!     - spectral truncation

  IF (LSPTRLC1) THEN
    CALL CAININ (ZVAZX)
    IF (.NOT.LELAM) THEN
      CALL SPTRLCZTL(ZVAZX,ZVAZG,NWTRMIN1,NWTRMAX1)
    ELSE
      CALL ESPTRLCZTL(ZVAZX,ZVAZG,NWTRMIN1,NWTRMAX1)
    ENDIF
    CALL CAIN (ZVAZG)

!     - norm control

    CALL SCAAS(KDIM,ZVAZG,ZVAZG,ZNORMV4)
  ENDIF

!     - inv of canonical inj

  CALL CAININ (ZVAZG)

!     - norm control

  CALL SCAAS(KDIM,ZVAZG,ZVAZG,ZNORMV5)

!     - adj of inverse of canonical injection

  CALL CAININAD (ZVAZG)

!     - adj of spectral truncation

  IF(LSPTRLC1) THEN
    CALL CAININ (ZVAZX)
    IF (.NOT.LELAM) THEN
      CALL SPTRLCZAD(ZVAZX,ZVAZG,NWTRMIN1,NWTRMAX1)
    ELSE
      CALL ESPTRLCZAD(ZVAZX,ZVAZG,NWTRMIN1,NWTRMAX1)
    ENDIF
    CALL CAIN (ZVAZG)
  ENDIF

!     - adj of localization operator

  IF(LOCNORM) CALL LCNORAD

!     - adj of linear integration

  N1HIS=0
  CALL CNT3AD
  N1HIS=1

!     - adj of spectral truncation

  IF(LSPTRLC0) THEN
    CALL CAININ (ZVAZX)
    IF (.NOT.LELAM) THEN
      CALL SPTRLCZAD(ZVAZX,ZVAZG,NWTRMIN0,NWTRMAX0)
    ELSE
      CALL ESPTRLCZAD(ZVAZX,ZVAZG,NWTRMIN0,NWTRMAX0)
    ENDIF
    CALL CAIN (ZVAZG)
  ENDIF

!     - adj of re-definition of norm at t0 

  IF (LNEWNORMT0) THEN
    CALL CAININ (ZVAZX)
    IF (.NOT.LELAM) THEN
      CALL CHNORMAD(ZVAZX,ZVAZG)
    ELSE
      CALL ECHNORMAD(ZVAZX,ZVAZG)
    ENDIF
    CALL CAIN (ZVAZG)
  ENDIF

!     - adj of canonical injection

  DO JN=1,KDIM
    ZVAZG(JN)=_ZERO_
  ENDDO
  CALL CAINAD (ZVAZG)

!     - norm control

  CALL SCAAS(KDIM,ZVAZG,ZVAZG,ZNORMV6)

!     - from IFS-variables to pseudo-variables

  DO JN=1,KDIM
    PVAZOUT(JN)=ZVAZG(JN)*SCALPSQRT(JN)
  ENDDO

!     - norm control

  ZNORMV6LAN=_ZERO_
  DO JN=1,KDIM
    ZNORMV6LAN=ZNORMV6LAN+PVAZOUT(JN)*PVAZOUT(JN)
  ENDDO

!     - output the norm control

  WRITE(NULOUT,'('' >> Sub OPK <<'')')
  WRITE(NULOUT,'('' Norm2 V Lanczos: |V|2lan=<V;V> '')')
  WRITE(NULOUT,'('' Norm2 V: |V|2=<V;SCALP*V> '')')
!     WRITE(NULOUT,'('' Angle THETA between V1 and V2: '')')
!     WRITE(NULOUT,'(''   THETA=ACOS( <V1;SCALP*V2>/(|V1|*|V2|) )'')')
  WRITE(NULOUT,'('' V0: input vector '')')
  WRITE(NULOUT,'('' V7: vector after SPTRLCZTL (t=0) '')')
  WRITE(NULOUT,'('' V2: vector after CNT3TL'')')
  WRITE(NULOUT,'('' V3: vector after LOCNORTL '')')
  WRITE(NULOUT,'('' V4: vector after SPTRLCZTL (t=end) '')')
  WRITE(NULOUT,'('' V5: vector before adj int '')')
  WRITE(NULOUT,'('' V6: output vector '')')
!     WRITE(NULOUT,'('' THETA1: angle between V1 and V0 '')')
!     WRITE(NULOUT,'('' THETA2: angle between V2 and V0 '')')
!     WRITE(NULOUT,'('' THETA3: angle between V3 and V0 '')')
!     WRITE(NULOUT,'('' THETA4: angle between V3 and V1 '')')
  WRITE(NULOUT,'(''     |V0|2lan= '',E26.20)') ZNORMV0LAN
  WRITE(NULOUT,'(''     |V0|2= '',E26.20)') ZNORMV0
  WRITE(NULOUT,'(''     |V7|2= '',E26.20)') ZNORMV7
  WRITE(NULOUT,'(''     |V2|2= '',E26.20)') ZNORMV2
  WRITE(NULOUT,'(''     |V3|2= '',E26.20)') ZNORMV3
  WRITE(NULOUT,'(''     |V4|2= '',E26.20)') ZNORMV4
  WRITE(NULOUT,'(''     |V5|2= '',E26.20)') ZNORMV5
  WRITE(NULOUT,'(''     |V6|2= '',E26.20)') ZNORMV6
  WRITE(NULOUT,'(''     |V6|2lan= '',E26.20)') ZNORMV6LAN
!     WRITE(NULOUT,'(''         THETA1= '',E26.20)') ZTHETA1
!     WRITE(NULOUT,'(''         THETA2= '',E26.20)') ZTHETA2
!     WRITE(NULOUT,'(''         THETA3= '',E26.20)') ZTHETA3
!     WRITE(NULOUT,'(''         THETA4= '',E26.20)') ZTHETA4



!     ------------------------------------------------------------------
!     ------------------------------------------------------------------
ELSEIF((NLANTYPE == 5).or.(NLANTYPE == 6).or.&
       &(NLANTYPE == 8).or.(NLANTYPE == 9)) THEN
!     ------------------------------------------------------------------

!     NLANTYPE=5/6/8/9: adaption of nlantype=1 to run in control space
!                    nlantype=5:  OPM is identity
!                    nlantype=6:  OPM is Hessian
!                    -linear and adjoint integration with
!                    - local projection operator
!                    - initial spectral truncation
!                    - final spectral truncation

!     Solve the eigenvalue problem of the operator:
!     E(-1/2).S0*.L*.T*.S1*.E.S1.T.L.S0.E(-1/2)=
!     = E(1/2).E(-1).S0*.L*.T*.S1*.E.S1.T.L.S0.E(-1/2)

!     - coordinate transformation from variables normalized with respect
!       to the canonical Euclidean product (as in the Lanczos code), to
!       variables normalized with respect to the SCALP norm ( as in IFS)
!       [ E(-1/2) ]
!     - canonical injection
!     - spectral truncation [ S0 ]
!     - linear integration [ L ]
!     - gg localization [ T ]
!     - spectral truncation [ S1 ]
!     - inv of canonical inj
!     - adjoint of the inverse of the canonical injection [ E ]
!     - adj of spectral truncation [ S1* ]
!     - adj of gg localization [ T* ]
!     - adj of linear integration [ L* ]
!     - adj of spectral truncation [ S0* ]
!     - adj of can inj [ E(-1) ]
!     - inverse of coord transformation [ E(1/2) ]

  WRITE(NULOUT,*) 'VARIATIONAL LOGICALS BEFORE OPK'

  WRITE(NULOUT,'('' L131TL='',L1)') L131TL
  WRITE(NULOUT,'('' LOBSTL='',L1)') LOBSTL
  WRITE(NULOUT,'('' LSIMOB='',L1)') LSIMOB
  WRITE(NULOUT,'('' LOBSREF='',L1)') LOBSREF
  WRITE(NULOUT,'('' LOBSC1='',L1)') LOBSC1
  WRITE(NULOUT,'('' LOBS='',L1)') LOBS

  CALL ALLOCATE_VECTOR (ZVAZY,KDIM)
  CALL ALLOCATE_VECTOR (ZVAZH,KDIM)

! setting in 601

  L131TL=.FALSE.
  LOBSTL=.FALSE.
  LSIMOB=.TRUE.
  LOBS=.FALSE.

! copy the energy inner product weights into ZWEIGHTS

  NCONF=601
  IF (.NOT.LELAM) THEN
    CALL SUSCAL
  ELSE
    CALL SUESCAL
  ENDIF
  ZWEIGHTS(:) = SCALP(:)

! reset SCALP to the spectral inner product

  NCONF=131
  IF (.NOT.LELAM) THEN
    CALL SUSCAL
  ELSE
    CALL SUESCAL
  ENDIF

! needed for nstar2 & nstop2 & nstp

  CALL SU2YOM

  WRITE(NULOUT,*) 'NSTOP,NSTART,NSTP,NSTEP,NSTAR2,NSTOP2 =',&
   &NSTOP,NSTART,NSTP,NSTEP,NSTAR2,NSTOP2

!     - norm control

  ZNORMV0LAN = DOT_PRODUCT (PVAZIN(:),PVAZIN(:))

! from Euclidean inner product to spectral inner product

  WHERE (SCALPSQRT(:)/= _ZERO_ )
    ZVAZX(:) = PVAZIN(:) / SCALPSQRT(:)
  ELSEWHERE
    ZVAZX(:) = _ZERO_
  ENDWHERE

  ZNORMV0 = SUM(ZVAZX(:)*ZVAZX(:)*ZWEIGHTS(:))

! from control to model variables

  LSUBFG=.FALSE.
  ZVAZY = ZVAZX
  CALL CHAVARIN (ZVAZY)
  LSUBFG=.TRUE.

!     - zero specific humidity

  SPQ(:,:) = _ZERO_

!     - spectral truncation

  IF (LSPTRLC0) THEN
    CALL CAININ (ZVAZX)
    IF (.NOT.LELAM) THEN
      CALL SPTRLCZTL(ZVAZX,ZVAZG,NWTRMIN0,NWTRMAX0)
    ELSE
      CALL ESPTRLCZTL(ZVAZX,ZVAZG,NWTRMIN0,NWTRMAX0)
    ENDIF
    CALL CAIN (ZVAZG)
    ZNORMV7 = SUM (ZVAZG(:)*ZVAZG(:)*ZWEIGHTS(:))
  ENDIF

!     - extra projection

!j         CALL LCNORTL

!     - linear integration

  N1HIS=0
  NCONF=601
  CALL CNT3TL
  NCONF=131
  N1HIS=1

  CALL CAININ (ZVAZG)
  ZNORMV2 = SUM (ZVAZG(:)*ZVAZG(:)*ZWEIGHTS(:))

!     - call operator to localize the output field into a defined area
!       in gg space

  IF(LOCNORM) THEN
    CALL LCNORTL
    CALL CAININ (ZVAZG)
    ZNORMV3 = SUM (ZVAZG(:)*ZVAZG(:)*ZWEIGHTS(:))
  ENDIF

!     - spectral truncation

  IF (LSPTRLC1) THEN
    CALL CAININ (ZVAZX)
    IF (.NOT.LELAM) THEN
      CALL SPTRLCZTL(ZVAZX,ZVAZG,NWTRMIN1,NWTRMAX1)
    ELSE
      CALL ESPTRLCZTL(ZVAZX,ZVAZG,NWTRMIN1,NWTRMAX1)
    ENDIF
    CALL CAIN (ZVAZG)
    ZNORMV4 = SUM (ZVAZG(:)*ZVAZG(:)*ZWEIGHTS(:))
  ENDIF

!     - inv of canonical inj

!     - adj of inverse of canonical injection

  IF(NLANTYPE == 8.OR. NLANTYPE == 9) THEN
    LSUBFG=.FALSE.
    LLSKF=LSKF
    LSKF=.FALSE.
    SPQ(:,:) = _ZERO_
    CALL CHAVAR   (ZVAZH)
    CALL CHAVARAD (ZVAZH)
    SPQ(:,:) = _ZERO_
    LSUBFG=.TRUE.
    LSKF=LLSKF
  ELSE
    CALL CAININ (ZVAZX)
    WHERE (SCALP(:)/= _ZERO_ )
      ZVAZG(:) = ZVAZX(:)*ZWEIGHTS(:)/SCALP(:)
    ELSEWHERE
      ZVAZG(:) = _ZERO_
    ENDWHERE
    CALL CAININAD (ZVAZG)
  ENDIF

!     - adj of spectral truncation

  IF(LSPTRLC1) THEN
    CALL CAINAD (ZVAZX)
    IF (.NOT.LELAM) THEN
      CALL SPTRLCZAD(ZVAZX,ZVAZG,NWTRMIN1,NWTRMAX1)
    ELSE
      CALL ESPTRLCZAD(ZVAZX,ZVAZG,NWTRMIN1,NWTRMAX1)
    ENDIF
    CALL CAININAD (ZVAZG)
  ENDIF

!     - adj of localization operator

  IF(LOCNORM) CALL LCNORAD

!     - adj of linear integration

  N1HIS=0
  NCONF=601
  CALL CNT3AD
  NCONF=131
  N1HIS=1

!     - adjoint of extra projection

!j          CALL LCNORAD

!     - adj of spectral truncation

  IF(LSPTRLC0) THEN
    CALL CAINAD (ZVAZX)
    IF (.NOT.LELAM) THEN
      CALL SPTRLCZAD(ZVAZX,ZVAZG,NWTRMIN0,NWTRMAX0)
    ELSE
      CALL ESPTRLCZAD(ZVAZX,ZVAZG,NWTRMIN0,NWTRMAX0)
    ENDIF
    CALL CAININAD (ZVAZG)
  ENDIF

!     - zero specific humidity

  SPQ(:,:) = _ZERO_

  ZVAZG(:)=_ZERO_
  CALL CAINAD (ZVAZG)
  ZNORMV6 = SUM(ZVAZG(:)*ZVAZG(:)*ZWEIGHTS(:))

  LSUBFG=.FALSE.
  ZVAZH%local(:) = _ZERO_
  CALL CHAVARINAD (ZVAZH)
  PVAZOUT(:) = ZVAZH
  LSUBFG=.TRUE.

! reset some variational logicals to 131 setting

  L131TL=.TRUE.
  LOBSTL=.TRUE.
  LSIMOB=.FALSE.
  LOBS=.TRUE.

! back to Euclidean inner product space

  PVAZOUT(:) = PVAZOUT(:) * SCALPSQRT(:)
  ZNORMV6LAN = DOT_PRODUCT (PVAZOUT,PVAZOUT)

  CALL DEALLOCATE_VECTOR (ZVAZY)
  CALL DEALLOCATE_VECTOR (ZVAZH)

!     - output the norm control

  WRITE(NULOUT,'('' >> Sub OPK <<'')')
  WRITE(NULOUT,'('' Norm2 V Lanczos: |V|2lan=<V;V> '')')
  WRITE(NULOUT,'('' Norm2 V: |V|2=<V;SCALP*V> '')')
!     WRITE(NULOUT,'('' Angle THETA between V1 and V2: '')')
!     WRITE(NULOUT,'(''   THETA=ACOS( <V1;SCALP*V2>/(|V1|*|V2|) )'')')
  WRITE(NULOUT,'('' V0: input vector '')')
  WRITE(NULOUT,'('' V7: vector after SPTRLCZTL (t=0) '')')
  WRITE(NULOUT,'('' V2: vector after CNT3TL'')')
  WRITE(NULOUT,'('' V3: vector after LOCNORTL '')')
  WRITE(NULOUT,'('' V4: vector after SPTRLCZTL (t=end) '')')
  WRITE(NULOUT,'('' V5: vector before adj int '')')
  WRITE(NULOUT,'('' V6: output vector '')')
!     WRITE(NULOUT,'('' THETA1: angle between V1 and V0 '')')
!     WRITE(NULOUT,'('' THETA2: angle between V2 and V0 '')')
!     WRITE(NULOUT,'('' THETA3: angle between V3 and V0 '')')
!     WRITE(NULOUT,'('' THETA4: angle between V3 and V1 '')')
  WRITE(NULOUT,'(''     |V0|2lan= '',E26.20)') ZNORMV0LAN
  WRITE(NULOUT,'(''     |V0|2= '',E26.20)') ZNORMV0
  WRITE(NULOUT,'(''     |V7|2= '',E26.20)') ZNORMV7
  WRITE(NULOUT,'(''     |V2|2= '',E26.20)') ZNORMV2
  WRITE(NULOUT,'(''     |V3|2= '',E26.20)') ZNORMV3
  WRITE(NULOUT,'(''     |V4|2= '',E26.20)') ZNORMV4
  WRITE(NULOUT,'(''     |V6|2= '',E26.20)') ZNORMV6
  WRITE(NULOUT,'(''     |V6|2lan= '',E26.20)') ZNORMV6LAN
!     WRITE(NULOUT,'(''         THETA1= '',E26.20)') ZTHETA1
!     WRITE(NULOUT,'(''         THETA2= '',E26.20)') ZTHETA2
!     WRITE(NULOUT,'(''         THETA3= '',E26.20)') ZTHETA3
!     WRITE(NULOUT,'(''         THETA4= '',E26.20)') ZTHETA4

!     ------------------------------------------------------------------

!     ------------------------------------------------------------------
ELSEIF(NLANTYPE == 7) THEN
!     ------------------------------------------------------------------

!  copy of opm(NLANTYPE=6): Hessian of 3D-Var 

  ILANTYPE=NLANTYPE
  NLANTYPE=6

  CALL ALLOCATE_VECTOR (ZVAZY,KDIM)
  CALL ALLOCATE_VECTOR (ZVAZH,KDIM)

  ZVAZY = PVAZIN(:)
  CALL OPM(KDIM,ZVAZY,ZVAZH)
  PVAZOUT(:) = ZVAZH

  CALL DEALLOCATE_VECTOR (ZVAZY)
  CALL DEALLOCATE_VECTOR (ZVAZH)

  NLANTYPE=ILANTYPE

ENDIF

!     ------------------------------------------------------------------
NSIM4D=NSIM4D+1
!     -------------------------------------------------------------------
RETURN
END SUBROUTINE OPK
!     -------------------------------------------------------------------

