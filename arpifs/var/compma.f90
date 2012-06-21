      SUBROUTINE COMPMA

!**** *COMPMA*  - COST FUNCTION IN SPECTRAL SPACE MEASURING THE DEPARTURE
!                 BETWEEN THE MODEL AND THE EQUIVALENT OPERATIONAL ANALYSIS.

!     Purpose.
!     --------
!     EVALUATE THE COST-FUNCTION AND FILL SPA3 BY THE DEPARTURE :
!                       MODEL - OPERATIONAL ANALYSIS.

!**   Interface.
!     ----------
!        *CALL* *COMPMA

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
!        Jean-Noel Thepaut  *ECMWF*

!     Modifications.
!     --------------
!                  Original : 91-08-22
!        Modified 95-06-06 by L.Isaksen : Reordering of spectral arrays
!        Modified 96-02-20 by L.Isaksen :  NFLEV --> NFLEVG
!        Modified 96-05-05 by L.Isaksen : Energy calculations MP'ed
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,NFTHER   ,NFD2D    ,
     &            NSMAX    ,NSPEC2   ,NUMP
      USE YOMDYN   , ONLY : TSTEP
      USE YOMLUN   , ONLY : NULOUT   ,NULUSR3
      USE YOMCT0   , ONLY : NPROC    ,LALLOPR
      USE YOMCT3   , ONLY : NSTEP
      USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SP5VOR   ,SP5DIV   ,
     &            SPHV     ,SP5HV    ,SPSP     ,SP5SP
      USE YOMLAP   , ONLY : NASM0    ,MYMS     ,RLAPIN
      USE YOMVAR   , ONLY : NSIM4D   ,LMADIA
      USE YOMRIP   , ONLY : NSSSSS
      USE YOMMP    , ONLY : MYPROC   ,NPSP

      IMPLICIT LOGICAL(L)
!     ------------------------------------------------------------------
!     CHARACTER*16 CLSPT0,CAR1*5
      REAL,TARGET  ::  ZVNORM(NFLEVL,NUMP), ZDNORM(NFLEVL,NUMP)
      REAL,TARGET  ::  ZENORM(NFLEVL,NUMP), ZPNORM(NUMP)
      REAL,TARGET  ::  ZTHERN(NFLEVL,NUMP,NFTHER)

      REAL,ALLOCATABLE :: ZVNORMG(:,:), ZDNORMG(:,:), ZENORMG(:,:)
      REAL,ALLOCATABLE :: ZPNORMG(:), ZTHERNG(:,:,:)

      REAL ZVNORMGS(NFLEVG), ZDNORMGS(NFLEVG), ZENORMGS(NFLEVG)
      REAL ZPNORMGS, ZTHERNGS(NFLEVG,NFTHER)

      REAL ZTHERA(NFTHER)

!     ------------------------------------------------------------------

      ZUSLEVX=1./REAL(NFLEVG)

      IDEB=NINT(REAL(NSSSSS)/3600.)
      IINC=NINT(REAL(NSTEP)*TSTEP/3600.)
      IINC=IINC+IDEB
      ZZ=0.

!     ------------------------------------------------------------------

!*       2.  FILL SPA3
!           -----------

! Vorticity, Divergenge, Temperature, and humidity

      DO JNM=1,NSPEC2
        DO JLEV=1,NFLEVL
          SPVOR(JLEV,JNM)=SP5VOR(JLEV,JNM)-SPVOR(JLEV,JNM)
          SPDIV(JLEV,JNM)=SP5DIV(JLEV,JNM)-SPDIV(JLEV,JNM)
          SPHV(JLEV,JNM,1)=SP5HV(JLEV,JNM,1)-SPHV(JLEV,JNM,1)
          SPHV(JLEV,JNM,2)=SP5HV(JLEV,JNM,2)-SPHV(JLEV,JNM,2)
        ENDDO
      ENDDO

      DO JNM=1,NSPEC2
        SPSP(JNM)=EXP(SP5SP(JNM))-EXP(SPSP(JNM))
      ENDDO

!     ------------------------------------------------------------------

!*       3.    COMPUTE NORMS IN SPECTRAL SPACE.
!              --------------------------------

!*    3.1   VORTICITY AND DIVERGENCE.

      DO JLEV=1,NFLEVL
        DO JMLOC=1,NUMP
          ZVNORM(JLEV,JMLOC)=0.0
          ZDNORM(JLEV,JMLOC)=0.0
          IM = MYMS(JMLOC)
          IF (IM.NE.0) THEN
            DO JN=IM,NSMAX
              INM=NASM0(IM)+(JN-IM)*2
              ZVNORM(JLEV,JMLOC)=ZVNORM(JLEV,JMLOC) + 2.0*
     &          (SPVOR(JLEV,INM)**2+SPVOR(JLEV,INM+1)**2)
              ZDNORM(JLEV,JMLOC)=ZDNORM(JLEV,JMLOC) + 2.0*
     &          (SPDIV(JLEV,INM)**2+SPDIV(JLEV,INM+1)**2)
            ENDDO
          ELSE
            DO JN=1,NSMAX
              INM=NASM0(IM)+(JN-IM)*2
              ZVNORM(JLEV,JMLOC)=ZVNORM(JLEV,JMLOC) + SPVOR(JLEV,INM)**2
              ZDNORM(JLEV,JMLOC)=ZDNORM(JLEV,JMLOC) + SPDIV(JLEV,INM)**2
            ENDDO
          ENDIF
        ENDDO
      ENDDO

!*       3.2   THERMODYNAMIC VARIABLES.

      DO JVAR=1,NFTHER
        DO JLEV=1,NFLEVL
          DO JMLOC=1,NUMP
            ZTHERN(JLEV,JMLOC,JVAR)=0.0
            IM = MYMS(JMLOC)
            IF (IM.NE.0) THEN
              DO JN=IM,NSMAX
                INM=NASM0(IM)+(JN-IM)*2
                ZTHERN(JLEV,JMLOC,JVAR)=ZTHERN(JLEV,JMLOC,JVAR) + 2.0*
     &            (SPHV(JLEV,JMLOC,INM)**2+SPHV(JLEV,JMLOC,INM+1)**2)
              ENDDO
            ELSE
              DO JN=IM,NSMAX
                INM=NASM0(IM)+(JN-IM)*2
                ZTHERN(JLEV,JMLOC,JVAR)=ZTHERN(JLEV,JMLOC,JVAR) +
     &            SPHV(JLEV,JMLOC,INM)**2
              ENDDO
            ENDIF
          ENDDO
        ENDDO
      ENDDO

!*       3.3   SURFACE PRESSURE

      IF(NFD2D.GE.0.AND.NPSP.EQ.1)THEN
        DO JMLOC=1,NUMP
          ZPNORM(JMLOC)=0.0
          IM = MYMS(JMLOC)
          IF (IM.NE.0) THEN
            DO JN=IM,NSMAX
              INM=NASM0(IM)+(JN-IM)*2
              ZPNORM(JMLOC)=ZPNORM(JMLOC) +  2.0*
     &          (SPSP(INM)**2 + SPSP(INM+1)**2)
            ENDDO
          ELSE
            DO JN=0,NSMAX
              INM=NASM0(IM)+(JN-IM)*2
              ZPNORM(JMLOC)=ZPNORM(JMLOC) + SPSP(INM)**2
            ENDDO
          ENDIF
        ENDDO
      ELSE
        ZPNORM(:)=0.
      ENDIF

!*       3.4      KINETIC ENERGY

      DO JLEV=1,NFLEVL
        DO JMLOC=1,NUMP
          ZENORM(JLEV,JMLOC)=0.0
          IM=MYMS(JMLOC)
          IF (IM.EQ.0) THEN
            DO JN=IM,NSMAX
              INM=NASM0(IM)+JN*2
              ZENORM(JLEV,JMLOC)=ZENORM(JLEV,JMLOC) - 0.5*RLAPIN(JN)*
     &        (SPVOR(JLEV,INM)*SPVOR(JLEV,INM)
     &        +SPDIV(JLEV,INM)*SPDIV(JLEV,INM))
            ENDDO
          ELSE
            DO JN=IM,NSMAX
              INM=NASM0(IM)+(JN-IM)*2
              ZENORM(JLEV,JMLOC)=ZENORM(JLEV,JMLOC) - RLAPIN(JN)*
     &        (SPVOR(JLEV,INM  )*SPVOR(JLEV,INM  )
     &        +SPVOR(JLEV,INM+1)*SPVOR(JLEV,INM+1)
     &        +SPDIV(JLEV,INM  )*SPDIV(JLEV,INM  )
     &        +SPDIV(JLEV,INM+1)*SPDIV(JLEV,INM+1))
            ENDDO
          ENDIF
        ENDDO
      ENDDO

!  Communication necessary in the message passing version
!  Only PE0 is printing the diagnostics 

      IOMASTER=1
      IF (NPROC.EQ.1.OR.MYPROC.EQ.IOMASTER) THEN
        ALLOCATE ( ZVNORMG(NFLEVG,0:NSMAX) )
        ALLOCATE ( ZDNORMG(NFLEVG,0:NSMAX) )
        ALLOCATE ( ZTHERNG(NFLEVG,NFTHER,0:NSMAX) )
        ALLOCATE ( ZPNORMG(0:NSMAX) )
        ALLOCATE ( ZENORMG(NFLEVG,0:NSMAX) )
        IF (LALLOPR) THEN
          WRITE(NULOUT,9990) 'ZVNORMG  ',SIZE(ZVNORMG),SHAPE(ZVNORMG)
          WRITE(NULOUT,9990) 'ZDNORMG  ',SIZE(ZDNORMG),SHAPE(ZDNORMG)
          WRITE(NULOUT,9990) 'ZTHERNG  ',SIZE(ZTHERNG),SHAPE(ZTHERNG)
          WRITE(NULOUT,9990) 'ZPNORMG  ',SIZE(ZPNORMG),SHAPE(ZPNORMG)
          WRITE(NULOUT,9990) 'ZENORMG  ',SIZE(ZENORMG),SHAPE(ZENORMG)
        ENDIF
      ENDIF
      INUMPG=NSMAX+1
      IF (NPROC.GT.1) THEN
        IF (MYPROC.EQ.IOMASTER) THEN
          CALL RECVNORMS(ZVNORMG,ZDNORMG,ZTHERNG,ZPNORMG,ZENORMG)
        ELSE 
          CALL SENDNORMS(ZVNORM,ZDNORM,ZTHERN,ZPNORM,ZENORM,IOMASTER)
        ENDIF
      ELSE 
        ZVNORMG(:,0:NSMAX)=ZVNORM(:,1:NUMP)
        ZDNORMG(:,0:NSMAX)=ZDNORM(:,1:NUMP)
        ZTHERNG(:,:,0:NSMAX)=ZTHERN(:,:,1:NUMP)
        ZPNORMG(0:NSMAX)= ZPNORM(1:NUMP)
        ZENORMG(:,0:NSMAX)=ZENORM(:,1:NUMP)
      ENDIF

!  Index 0 is used for storing the accumulated values

      IF (NPROC.EQ.1.OR.MYPROC.EQ.IOMASTER) THEN
        DO JLEV=1,NFLEVG
          ZVNORMGS(JLEV)=SUM(ZVNORMG(JLEV,1:INUMPG))
          ZDNORMGS(JLEV)=SUM(ZDNORMG(JLEV,1:INUMPG))
          DO JVAR=1,NFTHER
            ZTHERNGS(JLEV,JVAR)=SUM(ZTHERNG(JLEV,1:INUMPG,JVAR))
          ENDDO
          ZENORMGS(JLEV)=SUM(ZENORMG(JLEV,1:INUMPG))
        ENDDO
        ZPNORMGS=SUM(ZPNORMG(1:INUMPG))

        ZVNORA=SUM(ZVNORMGS(:))*ZUSLEVX
        ZDNORA=SUM(ZDNORMGS(:))*ZUSLEVX
        DO JVAR=1,NFTHER
          ZTHERA(JVAR)=SUM(ZTHERNGS(:,JVAR))*ZUSLEVX
        ENDDO
        ZENORA=SUM(ZENORMGS(:))*ZUSLEVX

!       SUMMATION.

        DO JLEV=1,NFLEVG
          ZZ=ZZ +ZVNORMGS(JLEV  )**2+ZDNORMGS(JLEV  )**2
     &          +ZTHERNGS(JLEV,1)**2+ZTHERNGS(JLEV,2)**2
        ENDDO
        ZZ=ZZ+ZPNORMGS**2
        ZZ=SQRT(ZZ)

!*       3.5   PRINTS.

        WRITE(UNIT=NULOUT,FMT='(1X,''SIMULAT. = '',I4,2X,''HOUR = '',I3,
     &  2X,''NORM OF DIFF  MOD. - OP.AN. = '',E13.7)') NSIM4D, IINC, ZZ
        WRITE(NULOUT,'(1X,A,1X,E21.15)') ' SURFACE PRESSURE ',ZPNORMGS
        WRITE(NULOUT,'(6(1X,A))') 'LEV','    VORTICITY        '
     &    ,'    DIVERGENCE       ','   TEMPERATURE       '
     &    ,'    HUMIDITY         ','   KINETIC ENERGY    '
        I1=MIN(1,NFTHER)
        I2=MIN(2,NFTHER)
        WRITE(NULOUT,'(1X,A,5(1X,E21.15))') 'AVE',ZVNORA,ZDNORA,
     &                  ZTHERA(I1),ZTHERA(I2),ZENORA
        WRITE (NULUSR3) IINC,NSIM4D,ZZ,ZPNORM,ZVNORA,ZDNORA
     &                 ,ZTHERA(I1),ZTHERA(I2),ZENORA
        IF(LMADIA) THEN
          DO JLEV=1,NFLEVG
            WRITE(NULOUT,'(1X,I3,5(1X,E21.15))')JLEV,ZVNORMGS(JLEV),
     &       ZDNORMGS(JLEV),ZTHERNGS(JLEV,I1),ZTHERNGS(JLEV,I2),
     &       ZENORMGS(JLEV)
          ENDDO
        ENDIF
      ENDIF
      IF (NPROC.EQ.1.OR.MYPROC.EQ.IOMASTER) THEN
        DEALLOCATE (ZVNORMG)
        DEALLOCATE (ZDNORMG)
        DEALLOCATE (ZTHERNG)
        DEALLOCATE (ZPNORMG)
        DEALLOCATE (ZENORMG)
        IF (LALLOPR) THEN
          WRITE(NULOUT,9991) 'ZVNORMG  '
          WRITE(NULOUT,9991) 'ZDNORMG  '
          WRITE(NULOUT,9991) 'ZTHERNG  '
          WRITE(NULOUT,9991) 'ZPNORMG  '
          WRITE(NULOUT,9991) 'ZENORMG  '
        ENDIF
      ENDIF

 9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
 9991 FORMAT(1X,'ARRAY ',A10,' DEALLOCATED ')
!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE COMPMA
