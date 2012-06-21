      SUBROUTINE SUSPECG1(PSPVOR,PSPDIV,PSPT,PSPQ,PSPW,PSPS,
     & PSPSP,PSPOR,LDINOR,LDSPOR)


      USE YOMDIM   , ONLY : NDGL     ,NFLEVL   ,NFLEVG   ,NSMAX    ,
     &            NSPEC2   ,NUMP     ,LSPQ     ,LSPL     ,LSPI
      USE YOMGEM   , ONLY : NLOEN    ,NSTAGP   ,NGPTOT   ,NBDYSZ
      USE YOMLAP   , ONLY : NASM0    ,MYMS
      USE YOMCST   , ONLY : ROMEGA   ,RA
      USE YOMCT0   , ONLY : LMESSP
      USE YOMSTA   , ONLY : STTEM
      USE YOMDYN   , ONLY : NLOSP
      USE YOMMP    , ONLY : MYLEVS   ,NPSP

#ifdef DOC

!**** *SUSPECG1*  - Initialize the spectral fields using artificial data

!     Purpose.
!     --------
!           Initialize the spectral fields of the model

!**   Interface.
!     ----------
!        *CALL* *SUSPECG1(.....)*

!        Explicit arguments :
!        --------------------
!               PSPVOR etc. - spectral fields
!               LDINOR - switch for initializing the orography
!               LDSPOR - switch indicating whether spectral orography
!                        field has been read

!     Method.
!     -------
!        See documentation

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS


!     Author.
!     -------
!        George Mozdzynski *ECMWF*

!     Modifications.
!     --------------
!        Original : 97-09-18 from SUINIF (CY12R1 MPP version)
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!          - removal of argument .FALSE. in 'CALL SPEREESM'.
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)

      REAL PSPVOR(:,:),PSPDIV(:,:)
      REAL PSPT  (:,:),PSPQ  (:,:)
      REAL PSPW  (:,:),PSPS  (:,:)
      REAL PSPSP (:),PSPOR(:)
! === END OF INTERFACE BLOCK ===


      REAL ZREEL(NBDYSZ)




! CALCULATE 3D INPUT DATA (ROSSBY HAURWITZ WAVE)



! DEFINE WAVE
      DO JLEV=1,NFLEVL
        DO JMLOC=1,NUMP
          IM = MYMS(JMLOC)
          DO JN=IM,NSMAX
            ISP = NASM0(IM)+(JN-IM)*2
            PSPVOR(JLEV,ISP)=1.E-8 * IM * JN * MYLEVS(JLEV)
     &                      / ( REAL(NSMAX*NSMAX) * REAL(NFLEVG) )
            PSPDIV(JLEV,ISP)=0.
            IF (IM .NE. 0) THEN
              PSPVOR(JLEV,ISP+1)=0.
              PSPDIV(JLEV,ISP+1)=0.
            ENDIF
          ENDDO
        ENDDO
      ENDDO

      IN=4
      IMHW=3
      DO JLEV=1,NFLEVL
        DO JMLOC=1,NUMP
          IM = MYMS(JMLOC)
          IF (IM.EQ.IMHW) THEN
            PSPVOR(JLEV,NASM0(IM)+(IN-IM)*2)=2.E-6
            GOTO 114
          ENDIF
        ENDDO
  114   continue
      ENDDO

      IF (NPSP.EQ.1) THEN
        DO J=1,NSPEC2
          PSPSP(J)=0.
        ENDDO

! SOLVE LINEAR BALANCE EQUATION.

        ZCC=-2.0*ROMEGA*RA**2
        DO JMLOC=1,NUMP
          IM = MYMS(JMLOC)
          IF ( IM.LT.NSMAX .AND. IM .NE. 0) THEN
            DO JN=IM,NSMAX-1
              ISPI = NASM0(IM)+(JN-IM)*2+1
              PSPSP(ISPI)=0.0
            ENDDO
          ENDIF
        ENDDO
        DO JMLOC=1,NUMP
          IM = MYMS(JMLOC)
          IF (IM .LT. NSMAX) THEN
            INST=MAX(1,IM)
            DO JN=INST,NSMAX-1
              ISP=NASM0(IM)+(JN-IM)*2
              IF(JN.GT.IM) THEN
                ZSPVORM1=1.E-8 * IM * (JN-1) / (REAL(NSMAX*NSMAX)*
     &            REAL(NFLEVG))
                IF ((IM.EQ.IMHW).AND.(JN-1).EQ.IN) ZSPVORM1=2.E-6
              ELSE
                ZSPVORM1=0.0
              ENDIF
              IF ((IM.EQ.IMHW).AND.(JN+1).EQ.IN) THEN
                ZSPFACTOR=2.E-6
              ELSE
                ZSPFACTOR=1.E-8*IM*(JN+1)/(REAL(NSMAX*NSMAX)*
     &            REAL(NFLEVG))
              ENDIF
              PSPSP(ISP)=ZCC/(JN*(JN+1))*(
     &          SQRT(REAL((2*JN-1)*(JN+IM)*(JN-IM))/REAL(2*JN+1))*
     &          (1.+1./REAL(JN))*1./REAL(2*JN-1)*ZSPVORM1+
     &          SQRT(REAL((2*JN+3)*(JN-IM+1))/
     &          REAL((2*JN+1)*(JN+IM+1)))*
     &          REAL(JN+IM+1)/REAL(2*JN+3)*ZSPFACTOR)
     &          *(1.-1./REAL(JN+1))
            ENDDO
          ENDIF
        ENDDO
        IF (NUMP.GT.0 .AND. MYMS(1).EQ.0) THEN
          PSPSP(NASM0(0))=1.E5
        ENDIF

      ELSE

! PSPSP NOT USED FOR THIS PROCESS, RESET TO UNDEFINED VALUE

        DO J=1,NSPEC2
          PSPSP(J)=-999.
        ENDDO
      ENDIF

      IF( NLOSP.EQ.0 )THEN

! CONVERT TO LN(PS)

        ZREEL(:)=0.
        CALL SPEREESM(1,1,PSPSP,ZREEL)
        IF( LMESSP )THEN
          DO J=1,NGPTOT
            ZREEL(J)=LOG(ZREEL(J))
          ENDDO
        ELSE
          DO JGL=1,NDGL
            DO JLON=1,NLOEN(JGL)
              ZREEL(NSTAGP(JGL)+JLON)=LOG(ZREEL(NSTAGP(JGL)+JLON))
            ENDDO
          ENDDO
        ENDIF
        CALL REESPESM(1,1,PSPSP,ZREEL)
      ENDIF

! DEFINE TEMPERATURE AND HUMIDITY

      DO JLEV=1,NFLEVL
        DO JMLOC=1,NUMP
          IM = MYMS(JMLOC)
          DO JN=IM,NSMAX
            ISP = NASM0(IM)+(JN-IM)*2
            PSPT(JLEV,ISP)=1.E-05 * IM * JN * MYLEVS(JLEV)
     &                       / ( REAL(NSMAX*NSMAX) * REAL(NFLEVG) )
            IF( LSPQ )THEN
              PSPQ(JLEV,ISP)=1.E-09 * IM * JN * MYLEVS(JLEV)
     &         / ( REAL(NSMAX*NSMAX) * REAL(NFLEVG) )
            ENDIF
            IF (IM .NE. 0) THEN
              PSPT(JLEV,ISP+1)=0.
              IF( LSPQ )THEN
                PSPQ(JLEV,ISP+1)=0.
              ENDIF
            ENDIF
          ENDDO
        ENDDO
      ENDDO
      ZQMIN= 0.25E-5
      ZQMAX= 0.01
      IF (NUMP.GT.0 .AND. MYMS(1).EQ.0) THEN
        DO JLEV=1,NFLEVL
          PSPT(JLEV,NASM0(0))=STTEM(MYLEVS(JLEV))
          IF( LSPQ )THEN
            PSPQ(JLEV,NASM0(0))=ZQMIN+ (ZQMAX-ZQMIN)*
     &       MAX(0.,REAL(2*MYLEVS(JLEV))/REAL(NFLEVG)-1.)
          ENDIF
        ENDDO
      ENDIF

! DEFINE OROGRAPHY

      IF( LDINOR )THEN
        PSPOR(:)=0.
        DO JMLOC=1,NUMP
          IM = MYMS(JMLOC)
          DO JN=IM,NSMAX
            ISP = NASM0(IM)+(JN-IM)*2
            PSPOR(ISP)=1.E-05 * IM * JN  /  REAL(NSMAX*NSMAX)
            IF (IM .NE. 0) THEN
              PSPOR(ISP+1)=0.
            ENDIF
          ENDDO
        ENDDO
        IF (NUMP.GT.0 .AND. MYMS(1).EQ.0) THEN
          PSPOR(NASM0(0))=1000.
        ENDIF
        LDSPOR=.TRUE.
      ENDIF

! LIQUID WATER

      IF (LSPL) THEN
        DO JLEV=1,NFLEVL
          DO JNM=1,NSPEC2
            PSPW(JLEV,JNM)=0.0
          ENDDO
        ENDDO
      ENDIF

! ICE

      IF (LSPI) THEN
        DO JLEV=1,NFLEVL
          DO JNM=1,NSPEC2
            PSPS(JLEV,JNM)=0.0
          ENDDO
        ENDDO
      ENDIF


!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUSPECG1
