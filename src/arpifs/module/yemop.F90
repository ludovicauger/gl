MODULE YEMOP

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

! CEFLS   : pfn for lateral boundary compacted files (special internal file)
! CEFNLSH : pfn for lateral boundary coupling files (ALADIN file)

CHARACTER :: CEFLS*16
CHARACTER :: CEFNLSH*16

!     ------------------------------------------------------------------
END MODULE YEMOP
