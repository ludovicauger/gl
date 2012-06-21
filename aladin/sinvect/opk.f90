      SUBROUTINE OPK(KDIM,PVAZIN,PVAZOUT)


      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : NCONF    ,NSTART   ,NSTOP    ,LOBS     ,
     &            LOBSC1   ,LOBSREF  ,LSIMOB
      USE YOMCT1   , ONLY : N1HIS
      USE YOMCVA   , ONLY : NVAFRE   ,NVADIM   ,SCALP    ,SCALPSQRT
      USE YOMVAR   , ONLY : NSIM4D
      USE YOMLCZ   , ONLY : NLANCOUNT,NLANTYPE ,NWTRMIN0 ,NWTRMAX0 ,
     &            NWTRMIN1 ,NWTRMAX1 ,LANCZOS  ,LOCNORM  ,LSPTRLC0 ,
     &            LSPTRLC1 ,LNEWNORMT0
      USE YOMCT2   , ONLY : NSTAR2   ,NSTOP2   ,NSTP
      USE YOMCT3   , ONLY : NSTEP
      USE YOMJG    , ONLY : LSUBFG   ,LSTABAL
      USE YOMVRTL  , ONLY : L131TL   ,LOBSTL
      USE YOMSKF   , ONLY : LSKF
      USE YOMSP    , ONLY : SPQ
      USE YEMCT0   , ONLY : NECRIPL  ,NECOTL   ,NECOAD
      USE YEMECAIN 
      USE YEM_LCZTOALD
      USE YOM_DISTRIBUTED_VECTORS
      USE SUB_SCAAS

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

!        ECAININ, ECAINAD, ECAIN, CNT3TL, CNT3AD,
!        ECHNORMTL,ECHNORMAD,ESPTRLCZTL,ESPTRLCZAD,ECVARU2I,ECVARU2IAD
!        SU2YOM , SUALLT , SUELLT,SUESCAL,CHAVARIN,CHAVARINAD

!     Reference.
!     ----------
!        ECMWF research department documentation of the IFS

!     Author.
!     -------
!        Claude Fischer    *CNRM/GMAP*
!         after the routine OPK in Arpege/IFS

!     Modifications.
!     --------------
!        Original : 92-02-25
!        Roberto Buizza : 93-10-25 Covariance matrix constraint when
!                                  computing optimal perturbations
!        F. Bouttier    : 94-10-07 New interface to CVARU3I/IAD
!        Roberto Buizza : 96-02-15 New op to re-define norm at t0
!        Jan Barkmeijer  : 96-10-21 option to run in control space
!        C. Fischer     : 98-04-23 Duplicate for Aladin (based on CY18T3)
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)
!     ------------------------------------------------------------------
      REAL ZVAZX(KDIM), ZVAZG(KDIM), PVAZIN(KDIM), PVAZOUT(KDIM)
      TYPE (distributed_vector) :: ZVAZY,ZVAZH
      REAL ZWEIGHTS(KDIM)
!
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

!     In case where no specific treatment of the lateral boundaries
!     is foreseen, either in TL or AD model,
!     force coupling at t0 (coupling at t+dt is then inconsistent)

      IF (NECOTL.EQ.0.OR.NECOAD.EQ.0) THEN
        NECRIPL=0
      ENDIF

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
          IF(SCALPSQRT(JN).EQ.0) THEN
            Z=0.
          ELSE
            Z=1./SCALPSQRT(JN) 
          ENDIF
          ZVAZX(JN)=PVAZIN(JN)*Z
        ENDDO

!     - norm control

        CALL SCAAS(KDIM,ZVAZX,ZVAZX,ZNORMV0)

!     - canonical inject

        CALL ECAIN(ZVAZX)

!     - re-definition of norm at t0 

        IF (LNEWNORMT0) THEN
          CALL ECAININ(ZVAZX)
          CALL ECHNORMTL(ZVAZX,ZVAZG)
          CALL ECAIN(ZVAZG)
        ENDIF

!     - spectral truncation

        IF (LSPTRLC0) THEN
          CALL ECAININ(ZVAZX)
          CALL ESPTRLCZTL(ZVAZX,ZVAZG,NWTRMIN0,NWTRMAX0)
          CALL ECAIN(ZVAZG)

!     - norm control

          CALL SCAAS(KDIM,ZVAZG,ZVAZG,ZNORMV7)
        ENDIF

!     - linear integration

        N1HIS=0
        CALL CNT3TL
        N1HIS=1

!     - norm control

        CALL ECAININ(ZVAZG)
        CALL SCAAS(KDIM,ZVAZG,ZVAZG,ZNORMV2)

!     - call operator to localize the output field into a defined area
!       in gg space

        IF(LOCNORM) THEN
          CALL LCNORTL

!     - norm control

          CALL ECAININ(ZVAZG)
          CALL SCAAS(KDIM,ZVAZG,ZVAZG,ZNORMV3)
        ENDIF

!     - spectral truncation

        IF (LSPTRLC1) THEN
          CALL ECAININ(ZVAZX)
          CALL ESPTRLCZTL(ZVAZX,ZVAZG,NWTRMIN1,NWTRMAX1)
          CALL ECAIN(ZVAZG)

!     - norm control

          CALL SCAAS(KDIM,ZVAZG,ZVAZG,ZNORMV4)
        ENDIF

!     - inv of canonical inj

        CALL ECAININ(ZVAZG)

!     - norm control

        CALL SCAAS(KDIM,ZVAZG,ZVAZG,ZNORMV5)

!     - adj of inverse of canonical injection

        CALL ECAININAD(ZVAZG)

!     - adj of spectral truncation

        IF(LSPTRLC1) THEN
          CALL ECAININ(ZVAZX)
          CALL ESPTRLCZAD(ZVAZX,ZVAZG,NWTRMIN1,NWTRMAX1)
          CALL ECAIN(ZVAZG)
        ENDIF

!     - adj of localization operator

        IF(LOCNORM) CALL LCNORAD

!     - adj of linear integration

        N1HIS=0
        CALL CNT3AD
        N1HIS=1

!     - adj of spectral truncation

        IF(LSPTRLC0) THEN
          CALL ECAININ(ZVAZX)
          CALL ESPTRLCZAD(ZVAZX,ZVAZG,NWTRMIN0,NWTRMAX0)
          CALL ECAIN(ZVAZG)
        ENDIF

!     - adj of re-definition of norm at t0 

        IF (LNEWNORMT0) THEN
          CALL ECAININ(ZVAZX)
          CALL ECHNORMAD(ZVAZX,ZVAZG)
          CALL ECAIN(ZVAZG)
        ENDIF

!     - adj of canonical injection

        DO JN=1,KDIM
          ZVAZG(JN)=0.
        ENDDO
        CALL ECAINAD(ZVAZG)

!     - norm control

        CALL SCAAS(KDIM,ZVAZG,ZVAZG,ZNORMV6)

!     - from IFS-variables to pseudo-variables

        DO JN=1,KDIM
          PVAZOUT(JN)=ZVAZG(JN)*SCALPSQRT(JN)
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
        WRITE(NULOUT,'('' V7: vector after ESPTRLCZTL (t=0) '')')
        WRITE(NULOUT,'('' V2: vector after CNT3TL'')')
        WRITE(NULOUT,'('' V3: vector after LOCNORTL '')')
        WRITE(NULOUT,'('' V4: vector after ESPTRLCZTL (t=end) '')')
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
        CALL LCZTOALD (ITYPE,PVAZIN,ZVAZX)

!     - canonical inject

        CALL ECAIN(ZVAZX)

!     - coordinate transformation form the variables defined in the space
!       where the pdf is isotropic, to model variables

        LLTOUCHQ=.TRUE.
        LNOQ=.TRUE.
        CALL CVARU3I(LLTOUCHQ)
        CALL ECVARU2I

!     - norm control

        CALL ECAININ (ZVAZX)
        CALL SCAAS (KDIM,ZVAZX,ZVAZX,ZNORMV1)

!     - spectral truncation

        IF (LSPTRLC0) THEN
          CALL ECAININ(ZVAZX)
          CALL ESPTRLCZTL(ZVAZX,ZVAZG,NWTRMIN0,NWTRMAX0)
          CALL ECAIN(ZVAZG)

!     - norm control

          CALL SCAAS(KDIM,ZVAZG,ZVAZG,ZNORMV7)
        ENDIF

!     - linear integration

        N1HIS=0
        CALL CNT3TL
        N1HIS=1

!     - norm control

        CALL ECAININ (ZVAZX)
        CALL SCAAS(KDIM,ZVAZX,ZVAZX,ZNORMV2)

!     - call operator to localize the output field into a defined area
!       in gg space

        IF(LOCNORM) THEN
          CALL LCNORTL

!     - norm control

          CALL ECAININ(ZVAZG)
          CALL SCAAS(KDIM,ZVAZG,ZVAZG,ZNORMV3)
        ENDIF

!     - spectral truncation

        IF (LSPTRLC1) THEN
          CALL ECAININ(ZVAZX)
          CALL ESPTRLCZTL(ZVAZX,ZVAZG,NWTRMIN1,NWTRMAX1)
          CALL ECAIN(ZVAZG)

!     - norm control

          CALL SCAAS(KDIM,ZVAZG,ZVAZG,ZNORMV4)
        ENDIF

!     - inv of canonical inj

        CALL ECAININ(ZVAZG)

!     - norm control

        CALL SCAAS(KDIM,ZVAZG,ZVAZG,ZNORMV5)

!     - adj of canonical injection

        CALL ECAININAD(ZVAZG)

!     - adj of spectral truncation

        IF(LSPTRLC1) THEN
          CALL ECAININ(ZVAZX)
          CALL ESPTRLCZAD(ZVAZX,ZVAZG,NWTRMIN1,NWTRMAX1)
          CALL ECAIN(ZVAZG)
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
          CALL ECAININ(ZVAZX)
          CALL ESPTRLCZAD(ZVAZX,ZVAZG,NWTRMIN0,NWTRMAX0)
          CALL ECAIN(ZVAZG)
        ENDIF

!     - adj of coordinate transf

        CALL ECVARU2IAD
        LLTOUCHQ=.TRUE.
        LNOQ=.TRUE.
        CALL CVARU3IAD(LLTOUCHQ)

!     - inv of canonical injection

        CALL ECAININ(ZVAZX)

!     - adj of coord tranf from real to complex

        ITYPE=1
        CALL LCZTOALD (ITYPE,ZVAZX,PVAZOUT)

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
        WRITE(NULOUT,'('' V7: vector after ESPTRLCZTL (t=0) '')')
        WRITE(NULOUT,'('' V2: vector after CNT3TL '')')
        WRITE(NULOUT,'('' V3: vector after LOCNORTL '')')
        WRITE(NULOUT,'('' V4: vector after ESPTRLCZTL (t=end) '')')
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
        CALL LCZTOALD (ITYPE,PVAZIN,ZVAZX)

!     - canonical inject

        CALL ECAIN(ZVAZX)

!     - coordinate transformation form the variables defined in the space
!       where the pdf is isotropic, to model variables

        LLTOUCHQ=.TRUE.
        LNOQ=.TRUE.
        CALL CVARU3I(LLTOUCHQ)
        CALL ECVARU2I

!     - norm control

        CALL ECAININ (ZVAZX)
        CALL SCAAS (KDIM,ZVAZX,ZVAZX,ZNORMV1)

!     - spectral truncation

        IF (LSPTRLC0) THEN
          CALL ECAININ(ZVAZX)
          CALL ESPTRLCZTL(ZVAZX,ZVAZG,NWTRMIN0,NWTRMAX0)
          CALL ECAIN(ZVAZG)

!     - norm control

          CALL SCAAS(KDIM,ZVAZG,ZVAZG,ZNORMV7)
        ENDIF

!     - call operator to localize the output field into a defined area
!       in gg space

        IF(LOCNORM) THEN
          CALL LCNORTL

!     - norm control

          CALL ECAININ(ZVAZG)
          CALL SCAAS(KDIM,ZVAZG,ZVAZG,ZNORMV3)
        ENDIF

!     - spectral truncation

        IF (LSPTRLC1) THEN
          CALL ECAININ(ZVAZX)
          CALL ESPTRLCZTL(ZVAZX,ZVAZG,NWTRMIN1,NWTRMAX1)
          CALL ECAIN(ZVAZG)

!     - norm control

          CALL SCAAS(KDIM,ZVAZG,ZVAZG,ZNORMV4)
        ENDIF

!     - inv of canonical inj

        CALL ECAININ(ZVAZG)

!     - norm control

        CALL SCAAS(KDIM,ZVAZG,ZVAZG,ZNORMV5)

!     - adj of canonical injection

        CALL ECAININAD(ZVAZG)

!     - adj of spectral truncation

        IF(LSPTRLC1) THEN
          CALL ECAININ(ZVAZX)
          CALL ESPTRLCZAD(ZVAZX,ZVAZG,NWTRMIN1,NWTRMAX1)
          CALL ECAIN(ZVAZG)
        ENDIF

!     - adj of localization operator

        IF(LOCNORM) CALL LCNORAD

!     - adj of spectral truncation

        IF(LSPTRLC0) THEN
          CALL ECAININ(ZVAZX)
          CALL ESPTRLCZAD(ZVAZX,ZVAZG,NWTRMIN0,NWTRMAX0)
          CALL ECAIN(ZVAZG)
        ENDIF

!     - adj of coordinate transf

        CALL ECVARU2IAD
        LLTOUCHQ=.TRUE.
        LNOQ=.TRUE.
        CALL CVARU3IAD(LLTOUCHQ)

!     - inv of canonical injection

        CALL ECAININ(ZVAZX)

!     - adj of coord tranf from real to complex

        ITYPE=1
        CALL LCZTOALD (ITYPE,ZVAZX,PVAZOUT)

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
        WRITE(NULOUT,'('' V7: vector after ESPTRLCZTL (t=0) '')')
        WRITE(NULOUT,'('' V3: vector after LOCNORTL '')')
        WRITE(NULOUT,'('' V4: vector after ESPTRLCZTL (t=end) '')')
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

        WRITE(NULOUT,*) 'NSTOP,NSTART,NSTP,NSTEP,NSTAR2,NSTOP2 =',
     &   NSTOP,NSTART,NSTP,NSTEP,NSTAR2,NSTOP2

        NCONF=601
        CALL SUESCAL

!----------------------------------------------------

        ZNORMV0LAN=0.
        DO JN=1,KDIM
          ZNORMV0LAN=ZNORMV0LAN+PVAZIN(JN)*PVAZIN(JN)
        ENDDO

!     - from pseudo-variables to IFS-variables in complex space

        DO JN=1,KDIM
          IF(SCALPSQRT(JN).EQ.0) THEN
            Z=0.
          ELSE
            Z=1./SCALPSQRT(JN) 
          ENDIF
          ZVAZX(JN)=PVAZIN(JN)*Z
        ENDDO

!     - norm control

        CALL SCAAS(KDIM,ZVAZX,ZVAZX,ZNORMV0)

!     - canonical inject

        CALL ECAIN(ZVAZX)

!     - re-definition of norm at t0 

        IF (LNEWNORMT0) THEN
          CALL ECAININ(ZVAZX)
          CALL ECHNORMTL(ZVAZX,ZVAZG)
          CALL ECAIN(ZVAZG)
        ENDIF

!     - spectral truncation

        IF (LSPTRLC0) THEN
          CALL ECAININ(ZVAZX)
          CALL ESPTRLCZTL(ZVAZX,ZVAZG,NWTRMIN0,NWTRMAX0)
          CALL ECAIN(ZVAZG)

!     - norm control

          CALL SCAAS(KDIM,ZVAZG,ZVAZG,ZNORMV7)
        ENDIF

!     - linear integration

        N1HIS=0
        CALL CNT3TL
        N1HIS=1

!     - norm control

        CALL ECAININ(ZVAZG)
        CALL SCAAS(KDIM,ZVAZG,ZVAZG,ZNORMV2)

!     - call operator to localize the output field into a defined area
!       in gg space

        IF(LOCNORM) THEN
          CALL LCNORTL

!     - norm control

          CALL ECAININ(ZVAZG)
          CALL SCAAS(KDIM,ZVAZG,ZVAZG,ZNORMV3)
        ENDIF

!     - spectral truncation

        IF (LSPTRLC1) THEN
          CALL ECAININ(ZVAZX)
          CALL ESPTRLCZTL(ZVAZX,ZVAZG,NWTRMIN1,NWTRMAX1)
          CALL ECAIN(ZVAZG)

!     - norm control

          CALL SCAAS(KDIM,ZVAZG,ZVAZG,ZNORMV4)
        ENDIF

!     - inv of canonical inj

        CALL ECAININ(ZVAZG)

!     - norm control

        CALL SCAAS(KDIM,ZVAZG,ZVAZG,ZNORMV5)

!     - adj of inverse of canonical injection

        CALL ECAININAD(ZVAZG)

!     - adj of spectral truncation

        IF(LSPTRLC1) THEN
          CALL ECAININ(ZVAZX)
          CALL ESPTRLCZAD(ZVAZX,ZVAZG,NWTRMIN1,NWTRMAX1)
          CALL ECAIN(ZVAZG)
        ENDIF

!     - adj of localization operator

        IF(LOCNORM) CALL LCNORAD

!     - adj of linear integration

        N1HIS=0
        CALL CNT3AD
        N1HIS=1

!     - adj of spectral truncation

        IF(LSPTRLC0) THEN
          CALL ECAININ(ZVAZX)
          CALL ESPTRLCZAD(ZVAZX,ZVAZG,NWTRMIN0,NWTRMAX0)
          CALL ECAIN(ZVAZG)
        ENDIF

!     - adj of re-definition of norm at t0 

        IF (LNEWNORMT0) THEN
          CALL ECAININ(ZVAZX)
          CALL ECHNORMAD(ZVAZX,ZVAZG)
          CALL ECAIN(ZVAZG)
        ENDIF

!     - adj of canonical injection

        DO JN=1,KDIM
          ZVAZG(JN)=0.
        ENDDO
        CALL ECAINAD(ZVAZG)

!     - norm control

        CALL SCAAS(KDIM,ZVAZG,ZVAZG,ZNORMV6)

!     - from IFS-variables to pseudo-variables

        DO JN=1,KDIM
          PVAZOUT(JN)=ZVAZG(JN)*SCALPSQRT(JN)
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
        WRITE(NULOUT,'('' V7: vector after ESPTRLCZTL (t=0) '')')
        WRITE(NULOUT,'('' V2: vector after CNT3TL'')')
        WRITE(NULOUT,'('' V3: vector after LOCNORTL '')')
        WRITE(NULOUT,'('' V4: vector after ESPTRLCZTL (t=end) '')')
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
      ELSEIF((NLANTYPE.EQ.5).or.(NLANTYPE.EQ.6).or.
     &       (NLANTYPE.EQ.8).or.(NLANTYPE.EQ.9)) THEN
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

! copy the energy inner product weights into ZWEIGHTS

        NCONF=601
        CALL SUESCAL
        ZWEIGHTS(:) = SCALP(:)

! reset SCALP to the spectral inner product

        NCONF=131
        CALL SUESCAL

! needed for nstar2 & nstop2 & nstp

        CALL SU2YOM

        WRITE(NULOUT,*) 'NSTOP,NSTART,NSTP,NSTEP,NSTAR2,NSTOP2 =',
     &   NSTOP,NSTART,NSTP,NSTEP,NSTAR2,NSTOP2

!     - norm control

        ZNORMV0LAN = DOT_PRODUCT (PVAZIN(:),PVAZIN(:))

! from Euclidean inner product to spectral inner product

!cs        CALL LCZTOIFS(1,PVAZIN,ZVAZX)
        CALL LCZTOALD(1,PVAZIN,ZVAZX)
        ZNORMV0 = SUM(ZVAZX(:)*ZVAZX(:)*ZWEIGHTS(:))

!     - canonical inject

        CALL ECAIN(ZVAZX)

!     - zero specific humidity

        SPQ(:,:) = 0.

! from control to model variables

        LSUBFG=.FALSE.    
        CALL CHAVARIN
        LSUBFG=.TRUE.

!     - spectral truncation

        IF (LSPTRLC0) THEN
          CALL ECAININ(ZVAZX)
          CALL ESPTRLCZTL(ZVAZX,ZVAZG,NWTRMIN0,NWTRMAX0)
          CALL ECAIN(ZVAZG)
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

        CALL ECAININ(ZVAZG)
        ZNORMV2 = SUM (ZVAZG(:)*ZVAZG(:)*ZWEIGHTS(:))

!     - call operator to localize the output field into a defined area
!       in gg space

        IF(LOCNORM) THEN
          CALL LCNORTL
          CALL ECAININ(ZVAZG)
          ZNORMV3 = SUM (ZVAZG(:)*ZVAZG(:)*ZWEIGHTS(:)) 
        ENDIF

!     - spectral truncation

        IF (LSPTRLC1) THEN
          CALL ECAININ(ZVAZX)
          CALL ESPTRLCZTL(ZVAZX,ZVAZG,NWTRMIN1,NWTRMAX1)
          CALL ECAIN(ZVAZG)
          ZNORMV4 = SUM (ZVAZG(:)*ZVAZG(:)*ZWEIGHTS(:))
        ENDIF

!     - inv of canonical inj

!     - adj of inverse of canonical injection

	IF(NLANTYPE.EQ.8 .OR. NLANTYPE.EQ.9) THEN
          LSUBFG=.FALSE.
          LLSKF=LSKF
          LSKF=.FALSE.
          CALL CHAVAR
          CALL CHAVARAD
          LSUBFG=.TRUE.
          LSKF=LLSKF
        ELSE
!cs          CALL CAININ (ZVAZX)
!cs          CALL LCZTOIFS (3,ZVAZX,ZVAZG)
          CALL ECAININ (ZVAZX)
	  CALL LCZTOALD (3,ZVAZX,ZVAZG)
          ZVAZG(:) = ZVAZG(:)*ZWEIGHTS(:)
          CALL ECAININAD(ZVAZG)
        ENDIF

!     - adj of spectral truncation

        IF(LSPTRLC1) THEN
          CALL ECAININ(ZVAZX)
          CALL ESPTRLCZAD(ZVAZX,ZVAZG,NWTRMIN1,NWTRMAX1)
          CALL ECAIN(ZVAZG)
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
          CALL ECAININ(ZVAZX)
          CALL ESPTRLCZAD(ZVAZX,ZVAZG,NWTRMIN0,NWTRMAX0)
          CALL ECAIN(ZVAZG)
        ENDIF

        ZVAZG(:)=0.
        CALL ECAINAD(ZVAZG)
        ZNORMV6 = SUM(ZVAZG(:)*ZVAZG(:)*ZWEIGHTS(:))

        LSUBFG=.FALSE.
        CALL CHAVARINAD
        LSUBFG=.TRUE.

!     - zero specific humidity

        SPQ(:,:) = 0.

!     - adj of canonical injection

        PVAZOUT(:) = 0.
        CALL ECAINAD(ZVAZG)

! reset of some variational logicals to 131 setting

        L131TL=.TRUE.
        LOBSTL=.TRUE.
        LSIMOB=.FALSE.
        LOBS=.TRUE.

! back to Euclidean inner product space

	ITYPE=2
!cs        CALL LCZTOIFS(ITYPE,PVAZOUT,PVAZOUT)
        CALL LCZTOALD(ITYPE,PVAZOUT,PVAZOUT)
        ZNORMV6LAN = DOT_PRODUCT (PVAZOUT,PVAZOUT)
       
!     - output the norm control

        WRITE(NULOUT,'('' >> Sub OPK <<'')')
        WRITE(NULOUT,'('' Norm2 V Lanczos: |V|2lan=<V;V> '')')
        WRITE(NULOUT,'('' Norm2 V: |V|2=<V;SCALP*V> '')')
!     WRITE(NULOUT,'('' Angle THETA between V1 and V2: '')')
!     WRITE(NULOUT,'(''   THETA=ACOS( <V1;SCALP*V2>/(|V1|*|V2|) )'')')
        WRITE(NULOUT,'('' V0: input vector '')')
        WRITE(NULOUT,'('' V7: vector after ESPTRLCZTL (t=0) '')')
        WRITE(NULOUT,'('' V2: vector after CNT3TL'')')
        WRITE(NULOUT,'('' V3: vector after LOCNORTL '')')
        WRITE(NULOUT,'('' V4: vector after ESPTRLCZTL (t=end) '')')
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
      ELSEIF(NLANTYPE.EQ.7) THEN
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
