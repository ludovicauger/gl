!*    NAMELIST NAMANCS - ANALYSIS CONSTAMNTS
#ifdef DOC

!     NAME      TYPE                  MEANING
!     ----      ----                  -------
!     NOBITS      I       NO. OF BITS PER WORD
!     NOBYTES     I       NO. OF BYTES PER WORD

!     RSHIPDH     R       SHIP DECK HEIGHT
!     RSANMOMH    R       SHIP ANEMOMETER HEIGHT
!     RSBAROMH    R       SHIP BAROMETER HEIGHT
!     RDRIBUDH    R       DRIBU DECK HEIGHT
!     RDANMOMH    R       DRIBU ANEMOMETER HEIGHT
!     RDBAROMH    R       DRIBU BAROMETER HEIGHT

#endif

NAMELIST/NAMNUMC/&
&NOBITS  ,NOBYTES &
&,RSHIPDH ,RSANMOMH,RSBAROMH &
&,RDRIBUDH,RDANMOMH,RDBAROMH

!-----------------------------------------------------------------------

