      SUBROUTINE SUALLR

!**** *SUALLR * - Allocate additional space for first guess.

!     Purpose.
!     --------
!           Allocate space for the grid-point and spectral first guess.
!           Compute the absolute address for each field for future use
!           in POINTER statements.

!**   Interface.
!     ----------
!        *CALL* *SUALLR*

!     Explicit arguments :  None
!     --------------------


!     Implicit arguments :
!     --------------------
!        Common  YOMDIM
!      ( Pointer block  YOMGT7 ,to be added)
!        Pointer block  YOMSP

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        ALLOCA - from Memory Manager

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 88-05-19
!        MODIFIED BY D. VASILJEVIC : 90-11-15
!        Modified by L.Labbe : 93-04-15 - reference array including orography -
!        Roberto Buizza : 93-10-28 To apply the covariance matrix constraint
!                                  when computing the optimal perturbations
!                                  in conf=601 
!        L. Isaksen : 95-06-06 - Reordering of spectral arrays
!        E. Holm    : 97-12-01 - Ozone included 
!     ------------------------------------------------------------------

      USE YOMCT0   , ONLY : NCNTVAR  ,LGUESS
      USE YOMDIM   , ONLY : NFTHER   ,NFPASS   ,NFD2D    ,NFC2D    ,
     &            NFLSUR   ,NSPEC2   ,NS3D     ,NS2D     ,LSPT     ,
     &            LSPQ     ,LSPO3    ,LSPL     ,LSPI     
      USE YOMLUN   , ONLY : NULOUT
      USE YOMSP    , ONLY : SP7A3    ,SP7A2    ,SPQPRIME ,SP7VOR   ,
     &            SP7DIV   ,SP7HV    ,SP7T     ,SP7Q     ,SP7O3    ,
     &            SP7W     ,SP7S     ,SP7SV    ,SP7D2D   ,SP7SP    ,
     &            SP7C2D   ,SP7OR
      USE YOMJG    , ONLY : LBEQLTL  ,LSTABAL

      IMPLICIT LOGICAL (L)

!     ------------------------------------------------------------------

!*       1.    ALLOCATE SPACE FOR ARRAYS.
!              --------------------------

!*       1.1   ALL FIELDS.
      ALLOCATE(SP7A3(NFLSUR,NSPEC2,NS3D))
      WRITE(NULOUT,9990) 'SP7A3    ',SIZE(SP7A3    ),SHAPE(SP7A3    )
      ALLOCATE(SP7A2(NSPEC2,NS2D))
      WRITE(NULOUT,9990) 'SP7A2    ',SIZE(SP7A2    ),SHAPE(SP7A2    )
      SP7VOR => SP7A3(1:NFLSUR,1:NSPEC2,1)
      SP7DIV => SP7A3(1:NFLSUR,1:NSPEC2,2)
      IF(NFTHER.GT.0) THEN
        SP7HV => SP7A3(1:NFLSUR,1:NSPEC2,3:2+NFTHER)
      ENDIF
      IPT = 3
      IF(LSPT) THEN
        SP7T => SP7A3(1:NFLSUR,1:NSPEC2,IPT)
        IPT = IPT+1
      ENDIF    
      IF(LSPQ) THEN
        SP7Q => SP7A3(1:NFLSUR,1:NSPEC2,IPT)
        IPT = IPT+1
      ENDIF    
      IF(LSPO3) THEN
        SP7O3 => SP7A3(1:NFLSUR,1:NSPEC2,IPT)
        IPT = IPT+1
      ENDIF    
      IF(LSPL) THEN
        SP7W => SP7A3(1:NFLSUR,1:NSPEC2,IPT)
        IPT = IPT+1
      ENDIF    
      IF(LSPI) THEN
        SP7S => SP7A3(1:NFLSUR,1:NSPEC2,IPT)
        IPT = IPT+1
      ENDIF    
      IF(NFPASS.GT.0) THEN
        SP7SV => SP7A3(1:NFLSUR,1:NSPEC2,2+NFTHER+1:2+NFTHER+NFPASS)
      ENDIF  
      IF(NFD2D.GT.0) THEN
        SP7D2D => SP7A2(1:NSPEC2,1:NFD2D)
        SP7SP  => SP7A2(1:NSPEC2,1)
      ENDIF  
      IF(NFC2D.GT.0) THEN
        SP7C2D  => SP7A2(1:NSPEC2,NFD2D+1:NFD2D+NFC2D)
        SP7OR   => SP7A2(1:NSPEC2,NFD2D+1)
      ENDIF  
      IF (LGUESS .AND. NCNTVAR.EQ.2 .AND..NOT.LBEQLTL .AND.
     &   .NOT. LSTABAL) THEN
        ALLOCATE(SPQPRIME(NFLSUR,NSPEC2))
        WRITE(NULOUT,9990) 'SPQPRIME ',SIZE(SPQPRIME ),SHAPE(SPQPRIME )
      ENDIF

!     ------------------------------------------------------------------
 9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',9I8)     

      RETURN
      END SUBROUTINE SUALLR
