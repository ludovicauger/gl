      SUBROUTINE PROORDSPE(KTRONC,KSPINDX,KSPZERO,PSPOLD,PSPNEW1)
!_____________________________________________________________
!
      IMPLICIT NONE
      INTEGER                      :: KTRONC
      INTEGER,DIMENSION(0:KTRONC)  :: KSPZERO
      INTEGER,DIMENSION(0:KTRONC)  :: NDIM0G
      INTEGER,DIMENSION((KTRONC+1)*(KTRONC+1)) :: KSPINDX
      REAL,DIMENSION((KTRONC+1)*(KTRONC+1)) :: PSPOLD
      REAL,DIMENSION((KTRONC+1)*(KTRONC+2)):: PSPNEW
      REAL,DIMENSION((KTRONC+1)*(KTRONC+2)):: PSPNEW1     
      INTEGER :: NSEFRE
      INTEGER :: JN,JM,II,ISP,IPOS ,JSP,IM

!     ------------------------------------------------------------------
         NSEFRE=(KTRONC+1)*(KTRONC+1)
       
!*       1.   Rearrange spectral data structure 
!             ---------------------------------

        DO JSP=1,NSEFRE
          PSPNEW(KSPINDX(JSP))=PSPOLD(JSP)
        ENDDO
        DO JN=0,KTRONC
          PSPNEW(KSPZERO(JN))=0.
        ENDDO
!               ICI le fichier est theoriquement comme sur le FUJI
!               apres il faut le mettre comme pour le grib
!                et la ca va faire mal .....
!      
!           on fait comme DANS wrmlppg.f 
!     ------------------------------------------------------------------
              
          IPOS=1 
          DO IM=0,KTRONC
          NDIM0G(IM)= IPOS
          IPOS = IPOS + (KTRONC +1 -IM ) * 2 
          ENDDO
!
          PSPNEW1=0.0
          II=0        
            DO JM=0,KTRONC
             DO JN=JM,KTRONC
             ISP=NDIM0G(JM)+(JN-JM)*2
             II=II+1
              PSPNEW1(II)=PSPNEW(ISP)
             ISP=ISP+1
             II=II+1
               IF(JM.NE.0) THEN
               PSPNEW1(II)=PSPNEW(ISP)
               ELSE
               PSPNEW1(II)=0.
             ENDIF 
             ENDDO
             ENDDO
      RETURN
!       
      END SUBROUTINE PROORDSPE
