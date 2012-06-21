      SUBROUTINE OPK(KDIM,PVAZIN,PVAZOUT)


      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : NCONF    ,NSTART   ,NSTOP    ,LOBS     ,
     &            LOBSC1   ,LOBSREF  ,LSIMOB
      USE YOMCT1   , ONLY : N1HIS
      USE YOMCVA   , ONLY : NVAFRE   ,NVADIM   ,SCALP
      USE YOMVAR   , ONLY : NSIM4D
      USE YOMLCZ   , ONLY : NLANCOUNT,NLANTYPE ,NWTRMIN0 ,NWTRMAX0 ,
     &            NWTRMIN1 ,NWTRMAX1 ,LANCZOS  ,LOCNORM  ,LSPTRLC0 ,
     &            LSPTRLC1 ,LNEWNORMT0
      USE YOMCT2   , ONLY : NSTAR2   ,NSTOP2   ,NSTP
      USE YOMCT3   , ONLY : NSTEP
      USE YOMJG    , ONLY : LSUBFG   ,LSTABAL
      USE YOMVRTL  , ONLY : L131TL   ,LOBSTL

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
!        F. Bouttier    : 94-10-07 New interface to CVARU3I/IAD
!        Roberto Buizza : 96-02-15 New op to re-define norm at t0
!        Jan Barkmeijer  : 96-10-21 option to run in control space
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)
!     ------------------------------------------------------------------
      REAL ZVAZX(KDIM), ZVAZG(KDIM),
     &     ZVAWRK(KDIM), ZVAWRK2(KDIM),
     &     PVAZIN(KDIM), PVAZOUT(KDIM),ZPX(KDIM),ZPY(KDIM),
     &     ZVAZH(KDIM), ZPXC(KDIM),ZVAZY(KDIM)
!     ------------------------------------------------------------------

!*    0. Variable initialization

      ZNORMV0LAN=9999.
      ZNORMV0=9999.
      ZNORMV1=9999.
      ZNORMV7=9999.
      ZNORMV2=9999.
      ZNORMV3=9999.
      ZNORMV4=9999.
      ZNORMV5=9999.
      ZNORMV6=9999.
      ZNORMV6LAN=9999.
      ZTHETA1=9999.
      ZTHETA2=9999.
      ZTHETA3=9999.
      ZTHETA4=9999.
!     ------------------------------------------------------------------

!*    1. Define the OPK operator for the Lanczos algorithm
!     ----------------------------------------------


      ZPI=2.*ASIN(1.)
      ZFACT=180./ZPI

!     Update Lanczos counter

      NLANCOUNT=NLANCOUNT+1
      WRITE(NULOUT,'('' >> Sub OPK << '')')
      WRITE(NULOUT,'('' - Lan counter= '',I5,'' - Int type= '',
     &      I2)') NLANCOUNT,NLANTYPE

!     ------------------------------------------------------------------
      IF(NLANTYPE.EQ.1) THEN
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

        ZNORMV0LAN=0.
        DO JN=1,KDIM
          ZNORMV0LAN=ZNORMV0LAN+PVAZIN(JN)*PVAZIN(JN)
        ENDDO

!     - from pseudo-variables to IFS-variables in complex space

        DO JN=1,KDIM
          IF(SCALP(JN).EQ.0) THEN
            Z=0.
          ELSE
            Z=SQRT(ABS( 1./SCALP(JN) ))
          ENDIF
          ZVAZX(JN)=PVAZIN(JN)*Z
        ENDDO

!     - norm control

        CALL SCAAS(KDIM,ZVAZX,ZVAZX,ZNORMV0)

!     - canonical inject

        CALL CAIN(KDIM,ZVAZX)

!     - re-definition of norm at t0 

        IF (LNEWNORMT0) THEN
          CALL CAININ(KDIM,ZVAZX)
          CALL CHNORMTL(ZVAZX,ZVAZG)
          CALL CAIN(KDIM,ZVAZG)
        ENDIF

!     - spectral truncation

        IF (LSPTRLC0) THEN
          CALL CAININ(KDIM,ZVAZX)
          CALL SPTRLCZTL(ZVAZX,ZVAZG,NWTRMIN0,NWTRMAX0)
          CALL CAIN(KDIM,ZVAZG)

!     - norm control

          CALL SCAAS(KDIM,ZVAZG,ZVAZG,ZNORMV7)
        ENDIF

!     - linear integration

        N1HIS=0
        CALL CNT3TL
        N1HIS=1

!     - norm control

        CALL CAININ(KDIM,ZVAZG)
        CALL SCAAS(KDIM,ZVAZG,ZVAZG,ZNORMV2)

!     - call operator to localize the output field into a defined area
!       in gg space

        IF(LOCNORM) THEN
          CALL LCNORTL

!     - norm control

          CALL CAININ(KDIM,ZVAZG)
          CALL SCAAS(KDIM,ZVAZG,ZVAZG,ZNORMV3)
        ENDIF

!     - spectral truncation

        IF (LSPTRLC1) THEN
          CALL CAININ(KDIM,ZVAZX)
          CALL SPTRLCZTL(ZVAZX,ZVAZG,NWTRMIN1,NWTRMAX1)
          CALL CAIN(KDIM,ZVAZG)

!     - norm control

          CALL SCAAS(KDIM,ZVAZG,ZVAZG,ZNORMV4)
        ENDIF

!     - inv of canonical inj

        CALL CAININ(KDIM,ZVAZG)

!     - norm control

        CALL SCAAS(KDIM,ZVAZG,ZVAZG,ZNORMV5)

!     - adj of inverse of canonical injection

        CALL CAININAD(KDIM,ZVAZG)

!     - adj of spectral truncation

        IF(LSPTRLC1) THEN
          CALL CAININ(KDIM,ZVAZX)
          CALL SPTRLCZAD(ZVAZX,ZVAZG,NWTRMIN1,NWTRMAX1)
          CALL CAIN(KDIM,ZVAZG)
        ENDIF

!     - adj of localization operator

        IF(LOCNORM) CALL LCNORAD

!     - adj of linear integration

        N1HIS=0
        CALL CNT3AD
        N1HIS=1

!     - adj of spectral truncation

        IF(LSPTRLC0) THEN
          CALL CAININ(KDIM,ZVAZX)
          CALL SPTRLCZAD(ZVAZX,ZVAZG,NWTRMIN0,NWTRMAX0)
          CALL CAIN(KDIM,ZVAZG)
        ENDIF

!     - adj of re-definition of norm at t0 

        IF (LNEWNORMT0) THEN
          CALL CAININ(KDIM,ZVAZX)
          CALL CHNORMAD(ZVAZX,ZVAZG)
          CALL CAIN(KDIM,ZVAZG)
        ENDIF

!     - adj of canonical injection

        DO JN=1,KDIM
          ZVAZG(JN)=0.
        ENDDO
        CALL CAINAD(KDIM,ZVAZG)

!     - norm control

        CALL SCAAS(KDIM,ZVAZG,ZVAZG,ZNORMV6)

!     - from IFS-variables to pseudo-variables

        DO JN=1,KDIM
          Z=SQRT(ABS( SCALP(JN) ))
          PVAZOUT(JN)=ZVAZG(JN)*Z
        ENDDO

!     - norm control

        ZNORMV6LAN=0.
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
      ELSEIF(NLANTYPE.EQ.2) THEN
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

        ZNORMV0LAN=0.
        DO JN=1,KDIM
          ZNORMV0LAN=ZNORMV0LAN+PVAZIN(JN)*PVAZIN(JN)
        ENDDO

!     - coord tranf from real to complex

        ITYPE=1
        CALL LCZTOIFS (ITYPE,PVAZIN,ZVAZX)

!     - canonical inject

        CALL CAIN(KDIM,ZVAZX)

!     - coordinate transformation form the variables defined in the space
!       where the pdf is isotropic, to model variables

        LLTOUCHQ=.TRUE.
        CALL CVARU3I(LLTOUCHQ)
        CALL CVARU2I

!     - norm control

        CALL CAININ (KDIM,ZVAZX)
        CALL SCAAS (KDIM,ZVAZX,ZVAZX,ZNORMV1)

!     - spectral truncation

        IF (LSPTRLC0) THEN
          CALL CAININ(KDIM,ZVAZX)
          CALL SPTRLCZTL(ZVAZX,ZVAZG,NWTRMIN0,NWTRMAX0)
          CALL CAIN(KDIM,ZVAZG)

!     - norm control

          CALL SCAAS(KDIM,ZVAZG,ZVAZG,ZNORMV7)
        ENDIF

!     - linear integration

        N1HIS=0
        CALL CNT3TL
        N1HIS=1

!     - norm control

        CALL CAININ (KDIM,ZVAZX)
        CALL SCAAS(KDIM,ZVAZX,ZVAZX,ZNORMV2)

!     - call operator to localize the output field into a defined area
!       in gg space

        IF(LOCNORM) THEN
          CALL LCNORTL

!     - norm control

          CALL CAININ(KDIM,ZVAZG)
          CALL SCAAS(KDIM,ZVAZG,ZVAZG,ZNORMV3)
        ENDIF

!     - spectral truncation

        IF (LSPTRLC1) THEN
          CALL CAININ(KDIM,ZVAZX)
          CALL SPTRLCZTL(ZVAZX,ZVAZG,NWTRMIN1,NWTRMAX1)
          CALL CAIN(KDIM,ZVAZG)

!     - norm control

          CALL SCAAS(KDIM,ZVAZG,ZVAZG,ZNORMV4)
        ENDIF

!     - inv of canonical inj

        CALL CAININ(KDIM,ZVAZG)

!     - norm control

        CALL SCAAS(KDIM,ZVAZG,ZVAZG,ZNORMV5)

!     - adj of canonical injection

        CALL CAININAD(KDIM,ZVAZG)

!     - adj of spectral truncation

        IF(LSPTRLC1) THEN
          CALL CAININ(KDIM,ZVAZX)
          CALL SPTRLCZAD(ZVAZX,ZVAZG,NWTRMIN1,NWTRMAX1)
          CALL CAIN(KDIM,ZVAZG)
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
          CALL CAININ(KDIM,ZVAZX)
          CALL SPTRLCZAD(ZVAZX,ZVAZG,NWTRMIN0,NWTRMAX0)
          CALL CAIN(KDIM,ZVAZG)
        ENDIF

!     - adj of coordinate transf

        CALL CVARU2IAD
        LLTOUCHQ=.TRUE.
        CALL CVARU3IAD(LLTOUCHQ)

!     - inv of canonical injection

        CALL CAININ(KDIM,ZVAZX)

!     - adj of coord tranf from real to complex

        ITYPE=1
        CALL LCZTOIFS (ITYPE,ZVAZX,PVAZOUT)

!     - norm control

        ZNORMV6LAN=0.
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
      ELSEIF(NLANTYPE.EQ.3) THEN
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

        ZNORMV0LAN=0.
        DO JN=1,KDIM
          ZNORMV0LAN=ZNORMV0LAN+PVAZIN(JN)*PVAZIN(JN)
        ENDDO

!     - coord tranf from real to complex

        ITYPE=1
        CALL LCZTOIFS (ITYPE,PVAZIN,ZVAZX)

!     - canonical inject

        CALL CAIN(KDIM,ZVAZX)

!     - coordinate transformation form the variables defined in the space
!       where the pdf is isotropic, to model variables

        LLTOUCHQ=.TRUE.
        CALL CVARU3I(LLTOUCHQ)
        CALL CVARU2I

!     - norm control

        CALL CAININ (KDIM,ZVAZX)
        CALL SCAAS (KDIM,ZVAZX,ZVAZX,ZNORMV1)

!     - spectral truncation

        IF (LSPTRLC0) THEN
          CALL CAININ(KDIM,ZVAZX)
          CALL SPTRLCZTL(ZVAZX,ZVAZG,NWTRMIN0,NWTRMAX0)
          CALL CAIN(KDIM,ZVAZG)

!     - norm control

          CALL SCAAS(KDIM,ZVAZG,ZVAZG,ZNORMV7)
        ENDIF

!     - call operator to localize the output field into a defined area
!       in gg space

        IF(LOCNORM) THEN
          CALL LCNORTL

!     - norm control

          CALL CAININ(KDIM,ZVAZG)
          CALL SCAAS(KDIM,ZVAZG,ZVAZG,ZNORMV3)
        ENDIF

!     - spectral truncation

        IF (LSPTRLC1) THEN
          CALL CAININ(KDIM,ZVAZX)
          CALL SPTRLCZTL(ZVAZX,ZVAZG,NWTRMIN1,NWTRMAX1)
          CALL CAIN(KDIM,ZVAZG)

!     - norm control

          CALL SCAAS(KDIM,ZVAZG,ZVAZG,ZNORMV4)
        ENDIF

!     - inv of canonical inj

        CALL CAININ(KDIM,ZVAZG)

!     - norm control

        CALL SCAAS(KDIM,ZVAZG,ZVAZG,ZNORMV5)

!     - adj of canonical injection

        CALL CAININAD(KDIM,ZVAZG)

!     - adj of spectral truncation

        IF(LSPTRLC1) THEN
          CALL CAININ(KDIM,ZVAZX)
          CALL SPTRLCZAD(ZVAZX,ZVAZG,NWTRMIN1,NWTRMAX1)
          CALL CAIN(KDIM,ZVAZG)
        ENDIF

!     - adj of localization operator

        IF(LOCNORM) CALL LCNORAD

!     - adj of spectral truncation

        IF(LSPTRLC0) THEN
          CALL CAININ(KDIM,ZVAZX)
          CALL SPTRLCZAD(ZVAZX,ZVAZG,NWTRMIN0,NWTRMAX0)
          CALL CAIN(KDIM,ZVAZG)
        ENDIF

!     - adj of coordinate transf

        CALL CVARU2IAD
        LLTOUCHQ=.TRUE.
        CALL CVARU3IAD(LLTOUCHQ)

!     - inv of canonical injection

        CALL CAININ(KDIM,ZVAZX)

!     - adj of coord tranf from real to complex

        ITYPE=1
        CALL LCZTOIFS (ITYPE,ZVAZX,PVAZOUT)

!     - norm control

        ZNORMV6LAN=0.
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
      ELSEIF(NLANTYPE.EQ.4) THEN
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
        CALL SUALLT

        WRITE(NULOUT,*) 'NSTOP,NSTART,NSTP,NSTEP,NSTAR2,NSTOP2 =',
     &   NSTOP,NSTART,NSTP,NSTEP,NSTAR2,NSTOP2

        NCONF=601
        IF(LSTABAL) THEN
          LSTABAL=.FALSE.
          CALL SUSCAL
          LSTABAL=.TRUE.
        ELSE
          CALL SUSCAL
        ENDIF

!----------------------------------------------------

        ZNORMV0LAN=0.
        DO JN=1,KDIM
          ZNORMV0LAN=ZNORMV0LAN+PVAZIN(JN)*PVAZIN(JN)
        ENDDO

!     - from pseudo-variables to IFS-variables in complex space

        DO JN=1,KDIM
          IF(SCALP(JN).EQ.0) THEN
            Z=0.
          ELSE
            Z=SQRT(ABS( 1./SCALP(JN) ))
          ENDIF
          ZVAZX(JN)=PVAZIN(JN)*Z
        ENDDO

!     - norm control

        CALL SCAAS(KDIM,ZVAZX,ZVAZX,ZNORMV0)

!     - canonical inject

        CALL CAIN(KDIM,ZVAZX)

!     - re-definition of norm at t0 

        IF (LNEWNORMT0) THEN
          CALL CAININ(KDIM,ZVAZX)
          CALL CHNORMTL(ZVAZX,ZVAZG)
          CALL CAIN(KDIM,ZVAZG)
        ENDIF

!     - spectral truncation

        IF (LSPTRLC0) THEN
          CALL CAININ(KDIM,ZVAZX)
          CALL SPTRLCZTL(ZVAZX,ZVAZG,NWTRMIN0,NWTRMAX0)
          CALL CAIN(KDIM,ZVAZG)

!     - norm control

          CALL SCAAS(KDIM,ZVAZG,ZVAZG,ZNORMV7)
        ENDIF

!     - linear integration

        N1HIS=0
        CALL CNT3TL
        N1HIS=1

!     - norm control

        CALL CAININ(KDIM,ZVAZG)
        CALL SCAAS(KDIM,ZVAZG,ZVAZG,ZNORMV2)

!     - call operator to localize the output field into a defined area
!       in gg space

        IF(LOCNORM) THEN
          CALL LCNORTL

!     - norm control

          CALL CAININ(KDIM,ZVAZG)
          CALL SCAAS(KDIM,ZVAZG,ZVAZG,ZNORMV3)
        ENDIF

!     - spectral truncation

        IF (LSPTRLC1) THEN
          CALL CAININ(KDIM,ZVAZX)
          CALL SPTRLCZTL(ZVAZX,ZVAZG,NWTRMIN1,NWTRMAX1)
          CALL CAIN(KDIM,ZVAZG)

!     - norm control

          CALL SCAAS(KDIM,ZVAZG,ZVAZG,ZNORMV4)
        ENDIF

!     - inv of canonical inj

        CALL CAININ(KDIM,ZVAZG)

!     - norm control

        CALL SCAAS(KDIM,ZVAZG,ZVAZG,ZNORMV5)

!     - adj of inverse of canonical injection

        CALL CAININAD(KDIM,ZVAZG)

!     - adj of spectral truncation

        IF(LSPTRLC1) THEN
          CALL CAININ(KDIM,ZVAZX)
          CALL SPTRLCZAD(ZVAZX,ZVAZG,NWTRMIN1,NWTRMAX1)
          CALL CAIN(KDIM,ZVAZG)
        ENDIF

!     - adj of localization operator

        IF(LOCNORM) CALL LCNORAD

!     - adj of linear integration

        N1HIS=0
        CALL CNT3AD
        N1HIS=1

!     - adj of spectral truncation

        IF(LSPTRLC0) THEN
          CALL CAININ(KDIM,ZVAZX)
          CALL SPTRLCZAD(ZVAZX,ZVAZG,NWTRMIN0,NWTRMAX0)
          CALL CAIN(KDIM,ZVAZG)
        ENDIF

!     - adj of re-definition of norm at t0 

        IF (LNEWNORMT0) THEN
          CALL CAININ(KDIM,ZVAZX)
          CALL CHNORMAD(ZVAZX,ZVAZG)
          CALL CAIN(KDIM,ZVAZG)
        ENDIF

!     - adj of canonical injection

        DO JN=1,KDIM
          ZVAZG(JN)=0.
        ENDDO
        CALL CAINAD(KDIM,ZVAZG)

!     - norm control

        CALL SCAAS(KDIM,ZVAZG,ZVAZG,ZNORMV6)

!     - from IFS-variables to pseudo-variables

        DO JN=1,KDIM
          Z=SQRT(ABS( SCALP(JN) ))
          PVAZOUT(JN)=ZVAZG(JN)*Z
        ENDDO

!     - norm control

        ZNORMV6LAN=0.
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
      ELSEIF((NLANTYPE.EQ.5).or.(NLANTYPE.EQ.6)) THEN
!     ------------------------------------------------------------------

!     NLANTYPE=5/6: adaption of nlantype=1 to run in control space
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

! setting in 601

        L131TL=.FALSE.
        LOBSTL=.FALSE.
        LSIMOB=.TRUE.
        LOBS=.FALSE.

! needed for nstar2 & nstop2 & nstp

        CALL SU2YOM
        CALL SUALLT

        WRITE(NULOUT,*) 'NSTOP,NSTART,NSTP,NSTEP,NSTAR2,NSTOP2 =',
     &   NSTOP,NSTART,NSTP,NSTEP,NSTAR2,NSTOP2

        NCONF=601
        IF(LSTABAL) THEN
          LSTABAL=.FALSE.
          CALL SUSCAL
          LSTABAL=.TRUE.
        ELSE
          CALL SUSCAL
        ENDIF

!     - norm control

        ZNORMV0LAN=0.
        DO JN=1,KDIM
          ZNORMV0LAN=ZNORMV0LAN+PVAZIN(JN)*PVAZIN(JN)
        ENDDO

!     - from pseudo-variables to IFS-variables in complex space

        DO JN=1,KDIM
          IF(SCALP(JN).EQ.0) THEN
            Z=0.
          ELSE
            Z=1.
          ENDIF
          ZVAZX(JN)=PVAZIN(JN)*Z
        ENDDO

        IF(.NOT.LSTABAL) THEN
          DO J=KDIM-NVAFRE,KDIM
            ZVAZX(J)=0.0
          ENDDO
        ENDIF

!     - norm control

        CALL SCAAS(KDIM,ZVAZX,ZVAZX,ZNORMV0)

!     - canonical inject

        CALL CAIN(KDIM,ZVAZX)

! from control to model variables

        LSUBFG=.FALSE.    
        CALL CHAVARIN
        LSUBFG=.TRUE.
        CALL CAININ(KDIM,ZVAZX)

!  compare nlantype=1

        CALL CAIN(KDIM,ZVAZX) 

!     - spectral truncation

        IF (LSPTRLC0) THEN
          CALL CAININ(KDIM,ZVAZX)
          CALL SPTRLCZTL(ZVAZX,ZVAZG,NWTRMIN0,NWTRMAX0)
          CALL CAIN(KDIM,ZVAZG)

!     - norm control

          CALL SCAAS(KDIM,ZVAZG,ZVAZG,ZNORMV7)
        ENDIF

!     - extra projection

!j         CALL LCNORTL

!     - linear integration

        N1HIS=0
        CALL CNT3TL
        N1HIS=1

!     - norm control

        CALL CAININ(KDIM,ZVAZG)

        CALL SCAAS(KDIM,ZVAZG,ZVAZG,ZNORMV2)

!     - call operator to localize the output field into a defined area
!       in gg space

        IF(LOCNORM) THEN
          CALL LCNORTL

!     - norm control

          CALL CAININ(KDIM,ZVAZG)
          CALL SCAAS(KDIM,ZVAZG,ZVAZG,ZNORMV3)
        ENDIF

!     - spectral truncation

        IF (LSPTRLC1) THEN
          CALL CAININ(KDIM,ZVAZX)
          CALL SPTRLCZTL(ZVAZX,ZVAZG,NWTRMIN1,NWTRMAX1)
          CALL CAIN(KDIM,ZVAZG)

!     - norm control

          CALL SCAAS(KDIM,ZVAZG,ZVAZG,ZNORMV4)
        ENDIF

!     - inv of canonical inj

        CALL CAININ(KDIM,ZVAZG)

!     - norm control

        CALL SCAAS(KDIM,ZVAZG,ZVAZG,ZNORMV5)

!     - adj of inverse of canonical injection

        CALL CAININAD(KDIM,ZVAZG)

!     - adj of spectral truncation

        IF(LSPTRLC1) THEN
          CALL CAININ(KDIM,ZVAZX)
          CALL SPTRLCZAD(ZVAZX,ZVAZG,NWTRMIN1,NWTRMAX1)
          CALL CAIN(KDIM,ZVAZG)
        ENDIF

!     - adj of localization operator

        IF(LOCNORM) CALL LCNORAD

!     - adj of linear integration

        N1HIS=0
        CALL CNT3AD
        N1HIS=1

!     - adjoint of extra projection

!j          CALL LCNORAD

!     - adj of spectral truncation

        IF(LSPTRLC0) THEN
          CALL CAININ(KDIM,ZVAZX)
          CALL SPTRLCZAD(ZVAZX,ZVAZG,NWTRMIN0,NWTRMAX0)
          CALL CAIN(KDIM,ZVAZG)
        ENDIF

!     - adj of canonical injection

! In this part the total multiplication factor
! ie cainad and with z is (1 or 2)

        DO JN=1,KDIM
          ZVAZG(JN)=0.
        ENDDO
        CALL CAINAD(KDIM,ZVAZG)

!     - norm control

        CALL SCAAS(KDIM,ZVAZG,ZVAZG,ZNORMV6)

!     - from IFS-variables to pseudo-variables

        DO JN=1,KDIM
          Z=SCALP(JN)
          PVAZOUT(JN)=ZVAZG(JN)*Z
        ENDDO

!  model to control variables

        CALL CAIN(NVADIM,PVAZOUT)
        LSUBFG=.FALSE.
        CALL CHAVARINAD
        LSUBFG=.TRUE.
        CALL CAININ(NVADIM,PVAZOUT)

!     - norm control

        ZNORMV6LAN=0.
        DO JN=1,KDIM
          ZNORMV6LAN=ZNORMV6LAN+PVAZOUT(JN)*PVAZOUT(JN)
        ENDDO

! reset of some variational logicals to 131 setting

        L131TL=.TRUE.
        LOBSTL=.TRUE.
        LSIMOB=.FALSE.
        LOBS=.TRUE.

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
      ELSEIF(NLANTYPE.EQ.7) THEN
!     ------------------------------------------------------------------

!  copy of opm(NLANTYPE=6): Hessian of 3D-Var 

        ILANTYPE=NLANTYPE
        NLANTYPE=6

        CALL OPM(KDIM,PVAZIN,PVAZOUT)

        NLANTYPE=ILANTYPE

      ENDIF

!     ------------------------------------------------------------------
      NSIM4D=NSIM4D+1
!     -------------------------------------------------------------------
      RETURN
      END SUBROUTINE OPK
!     -------------------------------------------------------------------
