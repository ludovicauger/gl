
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
!     RSHIPDH     R       SHIP DECK HEIGHT
!     RSANMOMH    R       SHIP ANEMOMETER HEIGHT
!     RSBAROMH    R       SHIP BAROMETER HEIGHT
!     RDRIBUDH    R       DRIBU DECK HEIGHT
!     RDANMOMH    R       DRIBU ANEMOMETER HEIGHT
!     RDBAROMH    R       DRIBU BAROMETER HEIGHT

#endif
NAMELIST/NAMNUMC/&
&NOBITS  ,NOBYTES &

&,RALPHA  ,RBETA   ,RGAMA &
&,RSHIPDH ,RSANMOMH,RSBAROMH &
&,RDRIBUDH,RDANMOMH,RDBAROMH

!-----------------------------------------------------------------------

