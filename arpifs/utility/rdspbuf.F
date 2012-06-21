      SUBROUTINE RDSPBUF(PSPA3,PSPA2,KIND)

!**** *RDSPBUF*  - read  additional spectral arrays

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *RDSPBUF(..)*

!        Explicit arguments :      PSPA3 - multilevel spectral array
!        --------------------      PSPA2 - single-level spectral array
!                                  KIND  - index


!        Implicit arguments :      None.
!        --------------------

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
!        M.Hamrud   *ECMWF*

!     Modifications.
!     --------------
!        Original : 94-03-22 (From RDSPEC)
!        Modified : 95-06-06 L. Isaksen   Reordering of spectral arrays
!                   95-10-12 F. Veerse    NFLEV/NFLSUR correction
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLSUR   ,NSPEC2   ,NS3D     ,NS2D
      USE YOMIOS   , ONLY : NIOSPBUF

      IMPLICIT LOGICAL(L)
      REAL PSPA3(NFLSUR,NSPEC2,NS3D)
      REAL PSPA2(NSPEC2,NS2D)
      REAL ZSPA3B(((NFLSUR*NSPEC2*NS3D-1)/512+1)*512)
      REAL ZSPA2B(((       NSPEC2*NS2D-1)/512+1)*512)
      INTEGER LOC

!     ------------------------------------------------------------------


!*       1.    OPEN FILES
!              ----------


      IMAXRECS=6
      INUMB=1
      IZBUFF=0
      IBUFLEN=0
      CALL MIOBUFR(NIOSPBUF,INUMB,IZBUFF,IZBUFF,IBUFLEN)
      CALL MIOSREC(NIOSPBUF,-1,0,IMAXRECS,0,0)

!     ------------------------------------------------------------------

!*       2.    READ  SPECTRAL DATA
!              -------------------


      IREC=2*KIND-1
      IB   = LOC(ZSPA3B)
      ILEN=0
      CALL MIOREAD (NIOSPBUF,IREC,ILEN,IB,'WAIT')
      IREC=2*KIND
      IB   = LOC(ZSPA2B)
      ILEN=0
      CALL MIOREAD (NIOSPBUF,IREC,ILEN,IB,'WAIT')

      II=0         
      DO JVAR=1,NS3D
        DO JNM=1,NSPEC2
          DO JLEV=1,NFLSUR
            II=II+1
            PSPA3(JLEV,JNM,JVAR)=ZSPA3B(II)
          ENDDO
        ENDDO
      ENDDO      

      II=0         
      DO JVAR=1,NS2D
        DO JNM=1,NSPEC2
          II=II+1
          PSPA2(JNM,JVAR)=ZSPA2B(II)
        ENDDO
      ENDDO      

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE RDSPBUF

