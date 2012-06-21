      SUBROUTINE SUALSPA


      USE YOMCT0   , ONLY : LNHDYN   ,NPRINTLEV,LALLOPR
      USE YOMDIM   , ONLY : NFTHER   ,NFPASS   ,NFLSUR   ,NSPEC2   ,
     &            NS3D     ,LSPT     ,LSPQ     ,LSPO3    ,LSPL     ,
     &            LSPI 
      USE YOMSP    , ONLY : SPA3     ,SPVOR    ,SPDIV    ,SPHV     ,
     &            SPT      ,SPQ      ,SPO3     ,SPW      ,SPS      ,
     &            SPSPD    ,SPSVD    ,SPSV
      USE YOMLUN   , ONLY : NULOUT

#ifdef DOC

!**** *SUALSPA * - Routine to allocate space for SPA3

!     Purpose.
!     --------
!           Allocate space for SPA3

!**   Interface.
!     ----------
!        *CALL* *SUALSPA*

!     Explicit arguments :  None
!     --------------------


!     Implicit arguments :
!     --------------------

!     Method.
!     -------
!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-10-26
!        Ryad El Khatib- 94/11/10 Non-hydrostatic variables
!        L.Isaksen  95-06-06 Reordering of spectral arrays
!        L.Isaksen  96-02-20 Adapted for Message Passing
!     R. El Khatib  98-04-23 make the pointers point somewhere in any case for safety
!        E.Holm     97-11-18 Ozone included
!     ------------------------------------------------------------------

#endif
      IMPLICIT LOGICAL (L)

      LLP = NPRINTLEV.GE.1 .OR. LALLOPR
      ALLOCATE(SPA3(NFLSUR,NSPEC2,NS3D))
      IF(LLP) THEN
        WRITE(NULOUT,9990) 'SPA3     ',SIZE(SPA3     ),SHAPE(SPA3     )
        LLFIRST=.FALSE.
      ENDIF  
      SPVOR => SPA3(1:NFLSUR,1:NSPEC2,1)
      SPDIV => SPA3(1:NFLSUR,1:NSPEC2,2)
      IF(NFTHER.GT.0) THEN
        SPHV => SPA3(1:NFLSUR,1:NSPEC2,3:2+NFTHER)
      ELSE
        SPHV => SPA3(1:1,1:1,1:1)
      ENDIF
      IPT = 3
      IF(LSPT) THEN
        SPT => SPA3(1:NFLSUR,1:NSPEC2,IPT)
        IPT = IPT+1
      ELSE
        SPT => SPA3(1:1,1:1,1)
      ENDIF    
      IF(LSPQ) THEN
        SPQ => SPA3(1:NFLSUR,1:NSPEC2,IPT)
        IPT = IPT+1
      ELSE
        SPQ => SPA3(1:1,1:1,1)
      ENDIF    
      IF(LSPO3) THEN
        SPO3 => SPA3(1:NFLSUR,1:NSPEC2,IPT)
        IPT = IPT+1
      ENDIF    
      IF(LSPL) THEN
        SPW => SPA3(1:NFLSUR,1:NSPEC2,IPT)
        IPT = IPT+1
      ELSE
        SPW => SPA3(1:1,1:1,1)
      ENDIF    
      IF(LSPI) THEN
        SPS => SPA3(1:NFLSUR,1:NSPEC2,IPT)
        IPT = IPT+1
      ELSE
        SPS => SPA3(1:1,1:1,1)
      ENDIF    
      IF(LNHDYN) THEN
        SPSPD => SPA3(1:NFLSUR,1:NSPEC2,IPT)
        IPT=IPT+1
        SPSVD => SPA3(1:NFLSUR,1:NSPEC2,IPT)
        IPT=IPT+1
      ELSE
        SPSPD => SPA3(1:1,1:1,1)
        SPSVD => SPA3(1:1,1:1,1)
      ENDIF
      IF(NFPASS.GT.0) THEN
        SPSV => SPA3(1:NFLSUR,1:NSPEC2,2+NFTHER+1:2+NFTHER+NFPASS)
      ELSE
        SPSV => SPA3(1:1,1:1,1:1) 
      ENDIF  

!     ------------------------------------------------------------------
 9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)     

      RETURN
      END SUBROUTINE SUALSPA

