      SUBROUTINE EPAK3W (PGT0, KPROMA, KFIELDS,KGL,KBEG)

!**** EPAK3W
!     -------

!     Purpose. Tranferrring one packet of type 0 state variable
!     -------- to GT3BUF holding the E+I area only

!**   Interface.
!     ----------

!        Explicit arguments :
!        --------------------
!                             PGT0   - array containing fields for transfer
!                             KPROMA - 1st dimension of PGT0
!                             KFIELDS- 2nd dimension of PGT0
!                             KGL    - first latitude in packet
!                             KBEG   - position in GT3BUF 

!        Implicit arguments :  Dimensions, scanning parameters
!        --------------------  description of E+I area

!     Method.
!     -------  Latitude by latitude transfer of points belonging to
!             the E+I zone only. Points in C zone are dropped.

!     Externals.
!     ----------
!               none

!     Reference.
!     ----------
!        Arpege/Aladin documentation and also documentation of Arepeg/IFS

!     Author.
!     -------
!        Alain Joly, CNRM/GMAP

!     Modifications.
!     --------------
!        2/10/92, original
!        Modified 96-05-22 : V.I. & L.D.  clean coupling
!        Modified 96-06-10 : L.D. -> AL06 rewrited
!        Modified 97-05-09 : D.Dvorak -> quadratic inerpolation of LBC
!        Modified 99-03-17 : C.Fischer - do some godam' cleaning
!      --------------------------------------------------------------------


      USE YOMDIM   , ONLY : NDGSAL   ,NFLEVG
      USE YEMDIM   , ONLY : NG3D3    ,NG2D3
      USE YEMGT3B  , ONLY : NBZONLW  ,NBZONLE  ,NELOEN   ,NBZONC   ,
     &            NEDLST   ,GT3BUF
      USE YEMDYN   , ONLY : NEFRCL
      USE YEMCT0   , ONLY : LQCPL    ,NDD01

      IMPLICIT LOGICAL (L)

!------------------------- 
      REAL PGT0(KPROMA,KFIELDS)

      IZGT=0
      IF (LQCPL) THEN
        IBEGA=NEDLST*(NG3D3*NFLEVG+NG2D3)
        IBEGB=2*IBEGA 
      ENDIF   

      IGT3=0
      DO JGL=NDGSAL,KGL-1
        DO I=1,NBZONLW(JGL)
          IGT3=IGT3+1
        ENDDO
        DO I=1,NBZONLE(JGL)
          IGT3=IGT3+1
        ENDDO
        DO I=1,NELOEN(JGL)
          IGT3=IGT3+1
        ENDDO
      ENDDO
      IGT3=IGT3*KFIELDS

!  ndd01 indikates initial state: ndd01=0 during integration
!                                      =1 for lbc from 0*T
!                                      =2 for lbc from 1*T

      DO JFLD=1,KFIELDS
        DO I=1,NBZONLW(KGL)
          IZGT = IZGT + 1
          IGT3=IGT3+1
          IF (LQCPL .AND. NDD01.EQ.0) THEN
            Z00=GT3BUF(IGT3+IBEGA)*REAL(NEFRCL)**2+
     &       GT3BUF(IGT3+IBEGB)*REAL(NEFRCL)+GT3BUF(IGT3)
            GT3BUF(IGT3+IBEGB)=(PGT0(IZGT,JFLD)-GT3BUF(IGT3))/
     &       (2*REAL(NEFRCL))
            GT3BUF(IGT3)=Z00
            GT3BUF(IGT3+IBEGA)=(PGT0(IZGT,JFLD)-GT3BUF(IGT3)-
     &       GT3BUF(IGT3+IBEGB)*REAL(NEFRCL))/REAL(NEFRCL)**2    
          ELSEIF (LQCPL .AND. (NDD01.EQ.1)) THEN
            GT3BUF(IGT3)=PGT0(IZGT,JFLD)
          ELSEIF (LQCPL .AND. (NDD01.EQ.2)) THEN
            GT3BUF(IGT3+IBEGB)=(PGT0(IZGT,JFLD)-GT3BUF(IGT3))/
     &       REAL(NEFRCL)   
            GT3BUF(IGT3+IBEGA)=0 
          ELSE  
            GT3BUF(IGT3+KBEG)=PGT0(IZGT,JFLD)
          ENDIF             
        ENDDO
        DO I=1,NBZONC(KGL)
          IZGT = IZGT + 1
        ENDDO
        DO I=1,NBZONLE(KGL)
          IZGT = IZGT + 1
          IGT3=IGT3+1
          IF (LQCPL .AND. NDD01.EQ.0) THEN
            Z00=GT3BUF(IGT3+IBEGA)*REAL(NEFRCL)**2+
     &       GT3BUF(IGT3+IBEGB)*REAL(NEFRCL)+GT3BUF(IGT3)
            GT3BUF(IGT3+IBEGB)=(PGT0(IZGT,JFLD)-GT3BUF(IGT3))/
     &       (2*REAL(NEFRCL))
            GT3BUF(IGT3)=Z00
            GT3BUF(IGT3+IBEGA)=(PGT0(IZGT,JFLD)-GT3BUF(IGT3)-
     &       GT3BUF(IGT3+IBEGB)*REAL(NEFRCL))/REAL(NEFRCL)**2    
          ELSEIF (LQCPL .AND. (NDD01.EQ.1)) THEN
            GT3BUF(IGT3)=PGT0(IZGT,JFLD)
          ELSEIF (LQCPL .AND. (NDD01.EQ.2)) THEN
            GT3BUF(IGT3+IBEGB)=(PGT0(IZGT,JFLD)-GT3BUF(IGT3))/
     &       REAL(NEFRCL)   
            GT3BUF(IGT3+IBEGA)=0 
          ELSE  
            GT3BUF(IGT3+KBEG)=PGT0(IZGT,JFLD)
          ENDIF   
        ENDDO
        DO I=1,NELOEN(KGL)
          IZGT = IZGT + 1
          IGT3=IGT3+1
          IF (LQCPL .AND. NDD01.EQ.0) THEN
            Z00=GT3BUF(IGT3+IBEGA)*REAL(NEFRCL)**2+
     &       GT3BUF(IGT3+IBEGB)*REAL(NEFRCL)+GT3BUF(IGT3)
            GT3BUF(IGT3+IBEGB)=(PGT0(IZGT,JFLD)-GT3BUF(IGT3))/
     &       (2*REAL(NEFRCL))
            GT3BUF(IGT3)=Z00
            GT3BUF(IGT3+IBEGA)=(PGT0(IZGT,JFLD)-GT3BUF(IGT3)-
     &       GT3BUF(IGT3+IBEGB)*REAL(NEFRCL))/REAL(NEFRCL)**2    
          ELSEIF (LQCPL .AND. (NDD01.EQ.1)) THEN
            GT3BUF(IGT3)=PGT0(IZGT,JFLD)
          ELSEIF (LQCPL .AND. (NDD01.EQ.2)) THEN
            GT3BUF(IGT3+IBEGB)=(PGT0(IZGT,JFLD)-GT3BUF(IGT3))/
     &       REAL(NEFRCL)   
            GT3BUF(IGT3+IBEGA)=0 
          ELSE  
            GT3BUF(IGT3+KBEG)=PGT0(IZGT,JFLD)
          ENDIF 
        ENDDO
        IZGT=0
      ENDDO

      RETURN
      END SUBROUTINE EPAK3W
