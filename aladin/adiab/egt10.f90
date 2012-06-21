      SUBROUTINE EGT10(KPROMA,KGT1,KFGPUA,PGT1)

!**** *EGT10* - set GT1 table to zero.   

!     Purpose.
!     --------
!          Security for the NH-SI part not to work on non initialized variables
!**   Interface.
!     ----------

!        Explicit arguments :  KPROMA : horizontal dimension
!        --------------------  KGT1   : dimension of gt1 fields 
!                              KFGPUA : dimension of gp gt1 fields 
!                              PGT1   : gt1 table                    

!        Implicit arguments :  none.
!        --------------------

!     Method.
!     -------
!             see documentation

!     Externals.
!     ----------

!     Reference.
!     ----------

!     Author.
!     -------
!        Radmila Bubnova  CNRM/GMAP/EXT

!        Original : June 1996
!     ------------------------------------------------------------------


      REAL PGT1(KPROMA,KGT1+KFGPUA)

!     ------------------------------------------------------------------


!     1. Fill by zero.     
!     ----------------

      IGT1D = KGT1 + KFGPUA
      DO JROF = 1, KPROMA
        DO JLEV = 1, IGT1D  
          PGT1(JROF,JLEV) = 0.
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE EGT10


