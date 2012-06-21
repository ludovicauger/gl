
!*    NAMELIST NAMNUMC - NUMERICAL PARAMETERS

!        D. VASILJEVIC   ECMWF     15/9/94

#ifdef DOC

!     NAME      TYPE                  MEANING
!     ----      ----                  -------
!     NOBITS      I       NO. OF BITS PER WORD
!     NOBYTES     I       NO. OF BYTES PER WORD

!     RALPHA      R       CONVERGENCE TEST COOEFICIENT
!     RBETA       R       CONVERGENCE TEST COOEFICIENT
!     RGAMA       R       CONVERGENCE TEST COOEFICIENT

#endif
      NAMELIST/NAMNUMC/
     & NOBITS  ,NOBYTES

     & ,RALPHA  ,RBETA   ,RGAMA

!-----------------------------------------------------------------------
