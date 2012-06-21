      SUBROUTINE REORDAD(PVOR,PDIV,PHGT,PVORA,PDIVA,PHGTA,KM,KDIR)


      USE YOMDIM   , ONLY : NCMAX    ,NCPEC2
      USE YOMLAP   , ONLY : NACM0

#ifdef DOC

!**** *REORDAD* - RE-ORDER FIELDS FOR NMI

!     PURPOSE.   TO REORDER THE FIELDS FOR NMI, EXTRACTING OR INCLUDING
!                      SPECTRAL COMPONENTS FOR ZONAL WAVENUMBER M
!     --------   

!**   INTERFACE.
!     ----------
!        *CALL* *REORDAD(PVOR,PDIV,PHGT,PVORA,PDIVA,PHGTA,KM,KDIR)*

!        EXPLICIT ARGUMENTS :  
!        --------------------  PVOR - VORTICITY    | 
!                              PDIV - DIVERGENCE   | all spectral comp.
!                              PHGT - GEOPOTENTIAL |
!                              PVORA- VORTICITY    |
!                              PDIVA- DIVERGENCE   |
!                              PHGTA- GEOPOTENTIAL |
!                              KM   - ZONAL WAVE NUMBER
!                              KDIR - SWITCH
!       IF KDIR=+1 THEN PXXXA IS OUTPUT AND PXXX INPUT (EXTRACTION) 
!       IF KDIR=-1 THEN PXXXA IS INPUT AND PXXX OUTPUT (FILLING)


!     METHOD.
!     -------

!     EXTERNALS.   NONE.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        LARS ISAKSEN  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 95-01-11
!        Modified : 95-06-06 L.Isaksen   Reordering of spectral arrays
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)
      REAL PVOR(NCPEC2),PDIV(NCPEC2),PHGT(NCPEC2)
      REAL PVORA(2*(NCMAX+1-KM)),PDIVA(2*(NCMAX+1-KM))
      REAL PHGTA(2*(NCMAX+1-KM))

!     ------------------------------------------------------------------

!*       1.    COPY FROM SPECTRAL ARRAYS TO "NMI" ARRAY.
!              -----------------------------------------


      IF (KDIR.EQ.1) THEN
        IF(KM.NE.0) THEN
!DIR$ IVDEP
!OCL NOVREC
          DO JN=KM,NCMAX
            IREVAL=JN+1-KM
            IMPVAL=NCMAX+1-KM+IREVAL
            INM=NACM0(KM)+(JN-KM)*2
            PVOR(INM)   = PVORA(IREVAL)
            PVOR(INM+1) = PVORA(IMPVAL)
            PDIV(INM)   = PDIVA(IREVAL)
            PDIV(INM+1) = PDIVA(IMPVAL)
            PHGT(INM)   = PHGTA(IREVAL)
            PHGT(INM+1) = PHGTA(IMPVAL)
          ENDDO
        ELSE
          DO JN=KM,NCMAX
            IREVAL=JN+1-KM
            INM=NACM0(KM)+(JN-KM)*2
            PVOR(INM) = PVORA(IREVAL)
            PDIV(INM) = PDIVA(IREVAL)
            PHGT(INM) = PHGTA(IREVAL)
          ENDDO
        ENDIF

!     ------------------------------------------------------------------

!*          2.    COPY FROM "NMI" ARRAY TO SPECTRAL ARRAY.
!                 ----------------------------------------


      ELSEIF (KDIR.EQ.-1) THEN
        IF(KM.NE.0) THEN
          DO JN=KM,NCMAX
            IREVAL=JN+1-KM
            IMPVAL=NCMAX+1-KM+IREVAL
            INM=NACM0(KM)+(JN-KM)*2
            PVORA(IREVAL) = PVOR(INM)
            PVORA(IMPVAL) = PVOR(INM+1)
            PDIVA(IREVAL) = PDIV(INM)
            PDIVA(IMPVAL) = PDIV(INM+1)
            PHGTA(IREVAL) = PHGT(INM)
            PHGTA(IMPVAL) = PHGT(INM+1)
          ENDDO
        ELSE
          DO JN=KM,NCMAX
            IREVAL=JN+1-KM
            INM=NACM0(KM)+(JN-KM)*2
            PVORA(IREVAL) = PVOR(INM)
            PDIVA(IREVAL) = PDIV(INM)
            PHGTA(IREVAL) = PHGT(INM)
          ENDDO
        ENDIF
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE REORDAD

