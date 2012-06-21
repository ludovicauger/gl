      SUBROUTINE RADOZC ( KIDIA , KFDIA , KLON , KTDIA , KLEV
     &                  , KRINT , KDLON , KSHIFT 
     &                  , PAPRS , PGEMU
     &                  , POZON                 )

!***********************************************************************
! CAUTION: THIS ROUTINE WORKS ONLY ON A NON-ROTATED, UNSTRETCHED GRID
!***********************************************************************

!**** *RADOZC* - COMPUTES DISTRIBUTION OF OZONE FROM CLIMATOLOGY

!     PURPOSE.
!     --------

!**   INTERFACE.
!     ----------
!        CALL *RADOZC* FROM *RADINT*

!        EXPLICIT ARGUMENTS :
!        --------------------
!     ==== INPUTS ===
!     ==== OUTPUTS ===

!        IMPLICIT ARGUMENTS :   NONE
!        --------------------

!     METHOD.
!     -------


!     EXTERNALS.
!     ----------

!          NONE

!     REFERENCE.
!     ----------

!        SEE RADIATION'S PART OF THE MODEL'S DOCUMENTATION AND
!        ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE "I.F.S"

!     AUTHOR.
!     -------
!     J.-J. MORCRETTE  E.C.M.W.F.    95/01/25

!     MODIFICATIONS.
!     --------------

!-----------------------------------------------------------------------

      USE YOMCST   , ONLY : R
      USE YOEOZOC  , ONLY : RSINC    ,ROZT     ,RPROC

      IMPLICIT LOGICAL (L)


!     -----------------------------------------------------------------

!*       0.1   ARGUMENTS.
!              ----------

      REAL PAPRS(KLON,KLEV+1),PGEMU(KLON)

      REAL POZON(KDLON,KLEV)
!     ----------------------------------------------------------------- 

!*       0.2   LOCAL ARRAYS.
!              -------------

      REAL ZOZLT(0:35) , ZOZON(KDLON,KLEV+1)
!     ------------------------------------------------------------------
!     ------------------------------------------------------------------
!     ------------------------------------------------------------------

!*         1.     LATITUDE INDEX WITHIN OZONE CLIMATOLOGY
!                 ---------------------------------------



      ZSIN=PGEMU(KIDIA)
      INLA=0
      ZSILAT=-9999.
      DO JL=18,1,-1
        IF (ZSIN.LE.RSINC(JL+1).AND.ZSIN.GE.RSINC(JL)) THEN
          INLA=JL
        ENDIF
      ENDDO
      IF (INLA.EQ.0) THEN 
        WRITE(0,*)' Problem with lat. interpolation in radozc!'
        CALL ABORT
      ENDIF
      ZSILAT=(ZSIN-RSINC(INLA))/(RSINC(INLA+1)-RSINC(INLA))

!     ------------------------------------------------------------------


!*         2.     LATITUDE INTERPOLATED FIELD
!                 ---------------------------


      IF(INLA.EQ.18.OR.INLA.EQ.1) THEN
        DO JC=0,35
          ZOZLT(JC)=ROZT(INLA,JC)         
        ENDDO
      ELSE
        DO JC=0,35
          ZOZLT(JC)=ROZT(INLA,JC)
     &     +ZSILAT*(ROZT(INLA+1,JC)-ROZT(INLA,JC))
        ENDDO
      ENDIF


!     ------------------------------------------------------------------

!*         3.     VERTICAL INTERPOLATION 
!                 ----------------------



      DO JK=1,KLEV+1
        IL=KSHIFT
        DO JL=KIDIA,KFDIA,KRINT
          IL=IL+1
          ZPMR=PAPRS(JL,JK)
          DO JC=0,34
            IF(ZPMR.GE.RPROC(JC).AND.ZPMR.LT.RPROC(JC+1)) THEN
              ZINTE=(ZPMR-RPROC(JC+1))
     &         /(RPROC(JC)-RPROC(JC+1))
              ZOZON(IL,JK)=ZOZLT(JC+1)
     &         +ZINTE*(ZOZLT(JC)-ZOZLT(JC+1))
            ENDIF  
          ENDDO
          IF(ZPMR.GE.RPROC(35)) ZOZON(IL,JK)=ZOZLT(35)
        ENDDO
      ENDDO

! INTEGRATION IN THE VERTICAL:
      IL=KSHIFT
      DO JL=KIDIA,KFDIA,KRINT
        IL=IL+1
        DO JK=1,KLEV
          POZON(IL,JK)=(PAPRS(JL,JK+1)-PAPRS(JL,JK))
     &     *(ZOZON(IL,JK)+ZOZON(IL,JK+1))*0.5
        ENDDO
      ENDDO

!     -----------------------------------------------------------

      RETURN
      END SUBROUTINE RADOZC
