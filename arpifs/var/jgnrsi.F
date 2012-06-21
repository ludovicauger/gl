      SUBROUTINE JGNRSI(LDTOUQ)

!**** *JGNRSI*   - DE-NORMALISATION OF
!*                 BACKGROUND ERRORS IN SPECTRAL SPACE

!     PURPOSE.
!     --------

!        DE-NORMALISATION OF
!        BACKGROUND ERRORS IN SPECTRAL SPACE

!**   INTERFACE.
!     ----------

!        *CALL* *JGNRS*

!        INPUT:
!          LDTOUQ : .TRUE. the Q field is modified
!                  .FALSE. the Q field is not touched

!        OUTPUT:

!     METHOD.
!     -------
!         Multiply by sigmas (autoadjoint operator)


!     EXTERNALS.
!     ----------


!     REFERENCE.
!     ----------

!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------

!        W. HECKLEY    *ECMWF*

!     MODIFICATIONS.
!     --------------

!        ORIGINAL    93-01-06.
!        F. Bouttier 94-10-10  Split JGNRS->JGNRS/JGNRSI,
!                                     suppress JGNRSAD
!        L. Isaksen  95-06-06  Reordering of spectral arrays
!        Mats Hamrud 95-12-15  Remove NFGM .ne. 1, cleaning
!        L. Isaksen  96-05-05  Adapted for Message Passing
!        M. Fisher   01:08:96 - Normalize vorticity and divergence with
!                               vorticity errors rather than wind errors
!        E. Holm     97-08-20  Ozone included
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVL   ,NSPEC2   ,LSPO3
      USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPT      ,SPQ      ,
     &            SPO3     ,SPSP
      USE YOMJG    , ONLY : LNOQ     ,LSTABAL  ,NFCEMVO  ,NFCEMD   ,
     &            NFCEMTU  ,NFCEMQ   ,NFCEMO3  ,NFCEMZ   ,FCEMN    ,
     &            FCEMNPU

      IMPLICIT LOGICAL (L)

      LOGICAL LDTOUQ

!     ------------------------------------------------------------------

!*    1.    DE-NORMALISATION BY BACKGROUND ERRORS
!           -------------------------------------

      IF (LSTABAL) THEN
        DO JLV=1,NFLEVL
          DO JFE=1,NSPEC2
            SPVOR(JLV,JFE) = SPVOR(JLV,JFE)*FCEMN(JLV,NFCEMVO)
            SPDIV(JLV,JFE) = SPDIV(JLV,JFE)*FCEMN(JLV,NFCEMD)
            SPT(  JLV,JFE) = SPT(  JLV,JFE)*FCEMN(JLV,NFCEMTU)
            IF (LDTOUQ .AND. .NOT.LNOQ) THEN
              SPQ(  JLV,JFE) = SPQ(  JLV,JFE)*FCEMN(JLV,NFCEMQ)
            ENDIF
            IF (LSPO3) THEN
              SPO3( JLV,JFE) = SPO3( JLV,JFE)*FCEMN(JLV,NFCEMO3)
            ENDIF
          ENDDO
        ENDDO
        DO JFE=1,NSPEC2
          SPSP(JFE) = SPSP(JFE)*FCEMNPU
        ENDDO
      ELSE
        DO JLV=1,NFLEVL
          DO JFE=1,NSPEC2
            SPVOR(JLV,JFE) = SPVOR(JLV,JFE)*FCEMN(JLV,NFCEMVO)
            SPDIV(JLV,JFE) = SPDIV(JLV,JFE)*FCEMN(JLV,NFCEMVO)
            SPT(  JLV,JFE) = SPT(  JLV,JFE)*FCEMN(JLV,NFCEMZ)
            IF (LDTOUQ .AND. .NOT.LNOQ) THEN
              SPQ(  JLV,JFE) = SPQ(  JLV,JFE)*FCEMN(JLV,NFCEMQ)
            ENDIF
          ENDDO
        ENDDO
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE JGNRSI
