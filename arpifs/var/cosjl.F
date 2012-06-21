      SUBROUTINE COSJL

!**** *COSJL*  - LINEAR COST FUNCTION IN SPECTRAL SPACE

!     Purpose.
!     --------
!     EVALUATE THE COST-FUNCTION AND THE GRADIENT

!**   Interface.
!     ----------
!        *CALL* *COSJL

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------

!                  Original : 87-10-15 under the name COSTRA
!       Modified F.Bouttier : 95-04-12 turn quadratic into linear cost
!       Modified L.Isaksen  : 95-06-06 Reordering of spectral arrays
!       Modified M.Hamrud   : 95-12-22 Change of ZGDU etc. layout
!       Modified M.Hamrud   : 95-10-30 Changed CLCONF def.
!       Modified L.Isaksen  : 96-04-04 Adapted for Message Passing
!       Modified G.Hello    : 97-07-22 Set-up. mask definition
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGL     ,NDLSM    ,NFLEVL   ,NF3D     ,
     &            NSMAX    ,NSPEC2
      USE YOMDYN   , ONLY : SIDELP   ,NLOSP    ,SIPR
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : LMESSP
      USE YOMCT3   , ONLY : NSTEP
      USE YOMCOSJR , ONLY : FSPALT   ,FSPSUR
      USE YOMCST   , ONLY : RPI
      USE YOMVV1   , ONLY : VVP00
      USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SP5VOR   ,SP5DIV   ,
     &            SPT      ,SPQ      ,SP5T     ,SP5Q     ,SPSP     ,
     &            SP5SP
      USE YOMLAP   , ONLY : NASM0
      USE YOMSTA   , ONLY : STTEM
      USE YOMVAR   , ONLY : NSIM4D   ,LMOSCA
      USE YOMLCZ   , ONLY : NLEVMIN  ,NLEVMAX  ,ALAT1    ,ALON1    ,
     &            ALAT3    ,ALON3    ,LOCNORM
      USE YOMLEG   , ONLY : RW
      USE YOMGEM   , ONLY : NLOEN    ,NSTAGP   ,NBDYSZ
      USE YOMMP    , ONLY : MYSETA   ,MYSETB   ,NPROCM   ,MYLEVS   ,
     &            NSTA     ,NONL     ,NPSP     ,NPTRFLOFF

      IMPLICIT LOGICAL(L)
!      -----------------------------------------------------------
      CHARACTER*9 CLCONF
      REAL ZFSPALT(NFLEVL,NF3D), ZFSUR
      REAL ZSPVOR(NFLEVL,NSPEC2),ZSPDIV(NFLEVL,NSPEC2)
      REAL ZSPT  (NFLEVL,NSPEC2),ZSPQ  (NFLEVL,NSPEC2)
      REAL ZSPSP (       NSPEC2)
      REAL ZBVOR(1,NSPEC2),ZBDIV(1,NSPEC2)
      REAL ZGDU(NBDYSZ),ZGDV(NBDYSZ)
      REAL ZGDSP(NBDYSZ),ZGDSP2(NBDYSZ)
      REAL ZSPU(1,NSPEC2),ZSPV(1,NSPEC2)
      REAL ZZF(5), ZZFSUM(5)

!     ZFSPALT(.,.,.) : CONTRIBUTION FOR THE COST FUNCTION OF EACH SET
!                      OF OBSERVATIONS (BY WAVE NUMBER)

!      --------------------------------------------------------------

!*       1. Starts COSTRA.
!           --------------

      CLCONF(1:9)='0GB0L0AA0'
      IF(LMOSCA)THEN
        CALL ABOR1('MOSCA NOT IMPLEMENTED FOR LINEAR COST FUNCTION !')
      ENDIF
!      --------------------------------------------------------------

!*       2. COMPUTATION OF THE COST FUNCTION AND ITS GRADIENT.
!           -------------------------------------------------


!          2.1 Save gradient in local array

      ZSPVOR(:,:)=SPVOR(:,:)
      ZSPDIV(:,:)=SPDIV(:,:)
      ZSPT(:,:)  =SPT(:,:)
      ZSPQ(:,:)  =SPQ(:,:)
      SPVOR(:,:) =SP5VOR(:,:)
      SPDIV(:,:) =SP5DIV(:,:)
      SPT(:,:)   =SP5T(:,:)
      SPQ(:,:)   =SP5Q(:,:)
      IF (NPSP.EQ.1) THEN
        ZSPSP(:)=SPSP(:)
        SPSP(:)=SP5SP(:)
      ENDIF
      ZGDSP(:)=0.

!          2.2 Subtract reference values (standard atmosphere) to traj

      IF (MYSETA.EQ.NPROCM(0)) THEN
        SPT(:,NASM0(0))=SPT(:,NASM0(0))-STTEM(:)
      ENDIF

      IF(NLOSP.EQ.1) THEN
        IF(MYSETA.EQ.NPROCM(0).AND.NPSP.EQ.1) THEN
          SPSP(NASM0(0))=SPSP(NASM0(0))-VVP00
        ENDIF
      ELSE
!         Log of surface pressure
        CALL SPEREESM(1,1,SPSP,ZGDSP,.FALSE.)
        DO JVAL=1,NBDYSZ
          ZGDSP(JVAL)=EXP(ZGDSP(JVAL))-VVP00
        ENDDO
        CALL REESPESM(1,1,SPSP,ZGDSP)
      ENDIF

!          2.3 Mask the difference

      IF(LOCNORM) THEN
!-----------------------------------------------
!     Mterre/Mmask=Pmoy*4PIR2/DP*DLON*Dsinlat*R2
        IF(ALON3.GE.ALON1) THEN
          ZDLON=ALON3 - ALON1
        ELSE
          ZDLON=(2*RPI - ALON1) + ALON3
        ENDIF
        IF((ALAT1.GE.ALAT3).AND.(ALAT3.GE.0.)) THEN
          ZDLAT=SIN(ALAT1)-SIN(ALAT3)
        ELSE
          IF((ALAT1.GE.ALAT3).AND.(ALAT1.LE.0)) THEN
            ZDLAT=ABS(SIN(ALAT1)-SIN(ALAT3))
          ENDIF
        ENDIF
        ZDP=0.
        DO JLEV=NLEVMIN,NLEVMAX
          ZDP=ZDP+SIDELP(JLEV)
        ENDDO

        ZRAP=(SIPR*4*RPI)/(ZDLON*ZDLAT*ZDP)
!------------------------------------------------
        CALL STEPO('0K0000000')
        CALL STEPOTL(CLCONF)
      ENDIF

!          2.4 Cost function = weighted mean of differences

      DO JLEV=1,NFLEVL
        ILEV=MYLEVS(JLEV)

!        2.4.1 Weights

        ZU=SIDELP(ILEV)/VVP00/1.
        ZV=SIDELP(ILEV)/VVP00/1.
        ZT=SIDELP(ILEV)/VVP00/1.
        ZQ=SIDELP(ILEV)/VVP00/1.E-4

        IF(LOCNORM) THEN
          ZU=ZU*ZRAP
          ZV=ZV*ZRAP
          ZT=ZT*ZRAP
          ZQ=ZQ*ZRAP
        ENDIF

!        2.4.2 Convert VOR,DIV to U,V

        ZBVOR(1,:)=SPVOR(JLEV,:)
        ZBDIV(1,:)=SPDIV(JLEV,:)

        CALL SPEUVSM(ZBVOR,ZBDIV,ZGDU,ZGDV,1,1,1,.FALSE.)
        CALL REESPESM(1,1,ZSPU,ZGDU)
        CALL REESPESM(1,1,ZSPV,ZGDV)

!        2.4.3 3D Contributions to cost-function

        IF (MYSETA.EQ.NPROCM(0)) THEN
          IWAVE0=1
          ZFSPALT(JLEV,1)=ZSPU(1,NASM0(0))*ZU
          ZFSPALT(JLEV,2)=ZSPV(1,NASM0(0))*ZV
          ZFSPALT(JLEV,3)=SPT (JLEV,NASM0(0))*ZT
          ZFSPALT(JLEV,4)=SPQ (JLEV,NASM0(0))*ZQ
          FSPALT(JLEV,1,IWAVE0)=FSPALT(JLEV,1,IWAVE0)+ZFSPALT(JLEV,1)
          FSPALT(JLEV,2,IWAVE0)=FSPALT(JLEV,2,IWAVE0)+ZFSPALT(JLEV,2)
          FSPALT(JLEV,3,IWAVE0)=FSPALT(JLEV,3,IWAVE0)+ZFSPALT(JLEV,3)
          FSPALT(JLEV,4,IWAVE0)=FSPALT(JLEV,4,IWAVE0)+ZFSPALT(JLEV,4)
        ELSE
          ZFSPALT(JLEV,1:4)=0.
        ENDIF

!        2.4.4 3D Gradients

        ZSPU(1,:)=0.
        ZSPV(1,:)=0.
        SPT (JLEV,:)=0.
        SPQ (JLEV,:)=0.

        IF (MYSETA.EQ.NPROCM(0)) THEN
          ZSPU(1,NASM0(0))=ZU
          ZSPV(1,NASM0(0))=ZV
          SPT (JLEV,NASM0(0))=ZT
          SPQ (JLEV,NASM0(0))=ZQ  
        ENDIF

!        2.4.5 Adjoint of convert VOR,DIV to U,V

!       Divide by scalar product in spectral space
        ZSPU(1,:)=ZSPU(1,:)/2.
        ZSPV(1,:)=ZSPV(1,:)/2.

        IF (MYSETA.EQ.NPROCM(0)) THEN
          DO JN=0,NSMAX
            ZSPU(1,NASM0(0)+2*JN)=ZSPU(1,NASM0(0)+2*JN)*2.
            ZSPV(1,NASM0(0)+2*JN)=ZSPV(1,NASM0(0)+2*JN)*2.
          ENDDO
        ENDIF
!       L2-norm adjoint of REESPESM
        CALL SPEREESM(1,1,ZSPU,ZGDU,.FALSE.)
        CALL SPEREESM(1,1,ZSPV,ZGDV,.FALSE.)
!       Multiply by scalar product in gridpoint space
        DO JGL=1,NDGL
          ZSCAL=RW(JGL)/REAL(NLOEN(JGL))
          IF (LMESSP) THEN
            IST=NSTA(NPTRFLOFF+JGL,MYSETB)
            IEND=NSTA(NPTRFLOFF+JGL,MYSETB)+NONL(NPTRFLOFF+JGL,MYSETB)-1
          ELSE
            IST=0
            IEND=NDLSM
          ENDIF
          DO JLO=IST,IEND
            ZGDU(JLO+NSTAGP(JGL))=ZGDU(JLO+NSTAGP(JGL))*ZSCAL
          ENDDO
        ENDDO

        IF (LMESSP) CALL ABOR1('COSJL: SPEUVAD NOT MESSAGE PASSED YET')
        CALL SPEUVAD(ZBVOR,ZBDIV,ZGDU,ZGDV,1,1,1,.FALSE.)

        SPVOR(JLEV,:)=ZBVOR(1,:)
        SPDIV(JLEV,:)=ZBDIV(1,:)

!                 End of 3D loop
      ENDDO

!         2.4.6 Cost and gradient for Surface pressure

!          Weight of Ps

      ZSP=1/100.
      IF(LOCNORM) THEN
        ZSP=ZSP*ZRAP
      ENDIF

      IF (NPSP.EQ.1) THEN
        IF (MYSETA.EQ.NPROCM(0)) THEN
          ZFSUR=SPSP(NASM0(0))*ZSP
          FSPSUR(1,1)=FSPSUR(1,1)+ZFSUR
        ENDIF
        IF(NLOSP.EQ.1)THEN
!          Gradient w.r.t. Ps
          SPSP(:)=0.
          IF (MYSETA.EQ.NPROCM(0)) SPSP(NASM0(0))=ZSP
        ELSE
!          Gradient w.r.t. Log(Ps) directly in gridpoint space
          CALL SPEREESM(1,1,SP5SP,ZGDSP,.FALSE.)
          DO JGL=1,NDGL
            IF (LMESSP) THEN
              IST=NSTA(NPTRFLOFF+JGL,MYSETB)
              IEND=NSTA(NPTRFLOFF+JGL,MYSETB)+
     &             NONL(NPTRFLOFF+JGL,MYSETB)-1
            ELSE
              IST=0
              IEND=NDLSM
            ENDIF
            DO JLO=IST,IEND
              ZGDSP2(JLO+NSTAGP(JGL))=ZSP*EXP(ZGDSP(JLO+NSTAGP(JGL)))
!    1                           *FLOAT(NLOEN(JGL))/RW(JGL)
            ENDDO
          ENDDO
!           Adjoint of SPEREESM
          CALL REESPESM(1,1,SPSP,ZGDSP2)

!          Only non-zero values modified

          IF (MYSETA.EQ.NPROCM(0)) THEN
            SPSP(2*(NSMAX+1):NSPEC2)=SPSP(2*(NSMAX+1):NSPEC2)*2.
          ELSE
            SPSP(:)=SPSP(:)*2.
          ENDIF
        ENDIF
      ELSE
        ZFSUR=0.
      ENDIF

!          2.5 Adjoint Mask

      IF(LOCNORM)THEN
        WRITE(NULOUT,*) 'GRADIENT NORMS BEFORE LOCAL MASKING:------'
        CALL SPNORM(0)
        CALL STEPOAD(CLCONF)
        WRITE(NULOUT,*) 'GRADIENT NORMS AFTER LOCAL MASKING:-------'
        CALL SPNORM(0)
      ELSE
        WRITE(NULOUT,*) 'NORMS OF THE ADDED GRADIENT:--------------'
      ENDIF
      WRITE(NULOUT,*) '------------------------------------------'

!          2.6 Add gradient

      SPVOR(:,:)=SPVOR(:,:)+ZSPVOR(:,:)
      SPDIV(:,:)=SPDIV(:,:)+ZSPDIV(:,:)
      SPT(:,:)  =SPT(:,:)  +ZSPT(:,:)
      SPQ(:,:)  =SPQ(:,:)  +ZSPQ(:,:)
      IF (NPSP.EQ.1) THEN
        SPSP(:)=SPSP(:)+ZSPSP(:)
      ENDIF

!     ------------------------------------------------------------------

!*       3. Writes diagnostics.
!           -------------------

!    Values are communicated here to achieve global values

      ZZF(1)=0.
      ZZF(2)=0.
      ZZF(3)=0.
      ZZF(4)=0.
      ZZF(5)=0.
      WRITE(NULOUT,*) 'Contributions to linear cost-function :'
      DO JLEV=1,NFLEVL
        WRITE(NULOUT,311) JLEV,(ZFSPALT(JLEV,JJ),JJ=1,4)
 311    FORMAT('LEV=',I3,' Cost U=',G13.3,' V=',G13.3,' T=',G13.3,
     &                   'Q=',G13.3)
        ZZF(5)=ZZF(5)+ZFSPALT(JLEV,1)+ZFSPALT(JLEV,2)+ZFSPALT(JLEV,3)+
     &      ZFSPALT(JLEV,4)
        ZZF(1)=ZZF(1)+ZFSPALT(JLEV,1)
        ZZF(2)=ZZF(2)+ZFSPALT(JLEV,2)
        ZZF(3)=ZZF(3)+ZFSPALT(JLEV,3)
        ZZF(4)=ZZF(4)+ZFSPALT(JLEV,4)
      ENDDO

      IF (NPSP.EQ.1) THEN
        WRITE(NULOUT,312) ZFSUR
 312    FORMAT(' Cost Ps=',G14.3)
        ZZF(5)=ZZF(5)+ZFSUR
      ENDIF

      CALL GATHERSUM(ZZF,ZZFSUM,5)

      WRITE(NULOUT,*) 'Total  U=',ZZFSUM(1),' V=',ZZFSUM(2),' T=',
     &  ZZFSUM(3),' Q=',ZZFSUM(4)

      WRITE(UNIT=NULOUT,FMT='(1X,''SIMUL= '',I3,2X,''NSTEP = ''
     & ,I3,2X,''CONTRIBUTION = '',E13.7)') NSIM4D, NSTEP, ZZFSUM(5)

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE COSJL
