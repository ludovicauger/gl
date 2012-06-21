      SUBROUTINE CHSYMEIG(PVEIG,PRITZ,KWEIG,KJEIG,KNEIG)


      USE YOMCVA   , ONLY : NVAFRE   ,NVADIM   ,SCALP    ,SCALPSQRT
      USE YOMJG    , ONLY : LSUBFG   ,LSTABAL
      USE YOMLCZ   , ONLY : NLANTYPE
      USE YOMLUN   , ONLY : NULOUT   ,NULUSR4
      USE YOMCAIN  , ONLY : CAIN     ,CAININ   ,CAINAD
      USE YOM_DISTRIBUTED_VECTORS

#ifdef DOC

!**** *CHSYMEIG* - 


!     Purpose.
!     --------
!        Check symmetry of OPK/OPM and whether SVs is solution of
!        the system   OPK x = lamda OPM x

!**   Interface.
!     ----------
!        *CALL* *CHSYMEIG(PVEIG,PRITZ,KWEIG,KJEIG,KNEIG)

!        Explicit arguments:
!        -------------------
!        - PVEIG   : selected sv
!        - PRITZ   : singular value
!        - KWEIG   : maximum number of wanted eigenvalues
!        - KJEIG   : index of selected sv
!        - KNEIG   : number of converged sv 
!     Externals:
!     ----------
!        -

!     Author
!     ------
!        JAN BARKMEIJER *ECMWF*

!     Remarks
!     ------------

!     Modifications
!     -------------
!      Original : 97-02-04

#endif
      IMPLICIT LOGICAL(L)
!     -----------------------------------------------------------------


      REAL ZVEC1(NVADIM),ZVEC2(NVADIM),ZVAZX(NVADIM),
     &     ZVAZY(NVADIM),PVEIG(NVADIM),PRITZ(KWEIG),
     &     ZVEC3(NVADIM)
      TYPE(distributed_vector) :: ZDV1,ZDV2

      CALL ALLOCATE_VECTOR(ZDV1,NVADIM)
      CALL ALLOCATE_VECTOR(ZDV2,NVADIM)

      IF(KJEIG.EQ.1) THEN

        DO J=1,NVADIM
          ZVEC1(J)=(1.+SIN(1.+J))*1.E-2
          ZVEC2(J)=(1.+SIN(2.+J))*1.E-2
          IF(SCALP(J).EQ.0.0) THEN
            ZVEC1(J)=0.0
            ZVEC2(J)=0.0
          ENDIF
        ENDDO

        IF(.NOT.LSTABAL) THEN
          DO  J=NVADIM-NVAFRE,NVADIM
            ZVEC1(J)=0.0
            ZVEC2(J)=0.0
          ENDDO
        ENDIF

        WRITE(NULOUT,*) 'SYMMCHAVARIN'
        ZNORM1=0.0
        ZNORM2=0.0
        LSUBFG=.FALSE.

        CALL CAIN (ZVEC1)
        CALL CHAVARIN
        CALL CAININ (ZVAZX) 
        DO J=1,NVADIM
          ZNORM1=ZNORM1+ZVEC2(J)*ZVAZX(J)
        ENDDO

        CALL CAIN (ZVEC2)
        CALL CHAVARINAD
        CALL CAININ (ZVAZY)     
        DO J=1,NVADIM 
          ZNORM2=ZNORM2+ZVEC1(J)*ZVAZY(J)
        ENDDO
        WRITE(NULOUT,*) 'SYMMETRIC1 CHAVARIN ',ZNORM1,ZNORM2
       
        ZNORM1=0.0
        ZNORM2=0.0
        DO J=1,NVADIM
          ZNORM1=ZNORM1+ZVAZX(J)*ZVEC2(J)*SCALP(J)
          ZNORM2=ZNORM2+ZVEC1(J)*ZVAZY(J)*SCALP(J)
        ENDDO
        WRITE(NULOUT,*) 'SYMMETRIC2 CHAVARIN ',ZNORM1,ZNORM2
      
        WRITE(NULOUT,*) 'EXTRA CHECK'
        CALL CAIN (ZVEC1)
        CALL CHAVARIN
        ZVAZX(:)=0.0
        CALL CAINAD (ZVAZX)
        ZNORM1=0.0
        ZNORM2=0.0
        DO J=1,NVADIM
          ZNORM1=ZNORM1+ZVAZX(J)*ZVEC2(J)*SCALP(J)
        ENDDO

        CALL CAIN (ZVEC2)
        CALL CHAVARINAD
        ZVAZY(:)=0.0
        CALL CAINAD (ZVAZY)
        DO J=1,NVADIM
          ZNORM2=ZNORM2+ZVEC1(J)*ZVAZY(J)*SCALP(J)
        ENDDO
      
        WRITE(NULOUT,*) 'EXTRA',ZNORM1,ZNORM2
      
      
        LSUBFG=.TRUE.

!*************  check OPK

        ZNORM1=0.0
        ZNORM2=0.0
        CALL OPK(NVADIM,ZVEC1,ZVAZX)

        DO J=1,NVADIM
          ZNORM1=ZNORM1+ZVEC2(J)*ZVAZX(J)
        ENDDO

        CALL OPK(NVADIM,ZVEC2,ZVAZY)

        DO J=1,NVADIM 
          ZNORM2=ZNORM2+ZVEC1(J)*ZVAZY(J)
        ENDDO
      
        WRITE(NULOUT,*) 'SYMMETRIC OPK ',ZNORM1,ZNORM2
        WRITE(NULUSR4,'('' SYMMETRIC OPK       = '',E26.20,1X,E26.20)') 
     &   ZNORM1,ZNORM2
      

!************* CHECK OPM

! loop for testing linearity

        ZFACTOR=1.E-3

        DO J=1,NVADIM
          ZVEC3(J)=ZVEC1(J)
        ENDDO

        DO JLIN=3,3
      
          IF(JLIN.EQ.3) ZFACTOR=1.0
          DO J=1,NVADIM
            ZVEC1(J)=ZVEC3(J)*ZFACTOR
          ENDDO
               
          ZNORM1=0.0
          ZNORM2=0.0    

          ZDV1 = ZVEC1(:)
          CALL OPM(NVADIM,ZDV1,ZDV2)
          ZVAZX(:) = ZDV2

          IUIT=NVADIM/50
          WRITE(NULOUT,*) 'ZVEC1,  OPM(ZVEC1)'
          WRITE(NULUSR4,'('' ZVEC1,  OPM(ZVEC1)'')') 

          DO J=1,NVADIM,IUIT
            WRITE(NULOUT,*) J,ZVEC1(J),ZVAZX(J)
            WRITE(NULUSR4,200) J,ZVEC1(J),ZVAZX(J)
          ENDDO
200       FORMAT(I7,2(E12.5,1X))

          DO J=1,NVADIM
            ZNORM1=ZNORM1+ZVEC2(J)*ZVAZX(J)
          ENDDO

          ZDV1 = ZVEC2(:)
          CALL OPM(NVADIM,ZDV1,ZDV2)
          ZVAZY(:) = ZDV2

          DO J=1,NVADIM
            ZNORM2=ZNORM2+ZVEC1(J)*ZVAZY(J)
          ENDDO

          WRITE(NULOUT,*) 'VERM FACTOR=',ZFACTOR
          WRITE(NULOUT,*) 'SYMMETRIC OPM ',ZNORM1,ZNORM2
          WRITE(NULUSR4,'('' SYMMETRIC OPM       = '',E26.20,1X,
     &     E26.20)') 
     &     ZNORM1,ZNORM2
      
        ENDDO
      
      ENDIF
      

!************* check eigenvectors

      IF((KJEIG.LE.3).OR.(KJEIG.EQ.KNEIG)) THEN
        WRITE(NULOUT,*) 'CHECK EIGENVECTOR ',KJEIG

        ZDV1 = PVEIG(:)
        CALL OPM(NVADIM,ZDV1,ZDV2)
        ZVEC2(:) = ZDV2
        CALL OPK(NVADIM,PVEIG,ZVEC1)
      
        ZNORM1=0.0
        ZNORM2=0.0
        ZNORM3=0.0
      
        DO J=1,NVADIM
          ZNORM1=ZNORM1+ZVEC1(J)*PVEIG(J)
          ZNORM2=ZNORM2+PVEIG(J)*PVEIG(J)
          ZNORM3=ZNORM3+ZVEC2(J)*PVEIG(J)
        ENDDO
      
        WRITE(NULOUT,*)
        WRITE(NULOUT,*) 'CHECK EIGENVECTOR', KJEIG
        WRITE(NULUSR4,'('' CHECK EIGENVECTOR  '',I4)') KJEIG
        WRITE(NULOUT,*) 'EIGENVECTOR, AX, LAMBA BX, MODEL'
        WRITE(NULOUT,*) ZNORM1,ZNORM2,ZNORM3,PRITZ(KJEIG)
      
        DO J=1,NVADIM
          ZVEC2(J)=ZVEC2(J)*PRITZ(KJEIG)
        ENDDO
!* 
! to model space

        LSUBFG=.FALSE.
        CALL CAIN (PVEIG)
        CALL CHAVARIN
        CALL CAININ (ZVAZX)
        LSUBFG=.TRUE.

        IF(NLANTYPE.EQ.4) THEN
          DO JN=1,NVADIM
            IF(SCALP(JN).EQ.0) THEN
              Z=0.
            ELSE
              Z=1./SCALPSQRT(JN)
            ENDIF
            ZVAZX(JN)=PVEIG(JN)*Z 
          ENDDO
        ENDIF

        ZNORM4=0.0
        DO J=1,NVADIM
          ZNORM4=ZNORM4+ZVAZX(J)*ZVAZX(J)*SCALP(J)
        ENDDO
        ZNORM4=SQRT(ZNORM4)      
        DO JK=1,NVADIM
          ZVAZX(JK)=ZVAZX(JK)/ZNORM4
        ENDDO

        IUIT=NVADIM/50
        DO J=1,NVADIM,IUIT 
          WRITE(NULOUT,188) J,PVEIG(J),ZVEC1(J),ZVEC2(J),ZVAZX(J)
          WRITE(NULUSR4,188) J,PVEIG(J),ZVEC1(J),ZVEC2(J),ZVAZX(J)
        ENDDO
188     FORMAT(I7,4(E12.5,1X))
      ENDIF
      
      CALL DEALLOCATE_VECTOR(ZDV1)
      CALL DEALLOCATE_VECTOR(ZDV2)

      RETURN
      END SUBROUTINE CHSYMEIG
      
