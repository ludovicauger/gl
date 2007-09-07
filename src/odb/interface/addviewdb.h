SUBROUTINE addviewdb(cdname, cdview, ldabort, ldenforce, kvhandle)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
character(len=*), intent(in) :: cdname, cdview
logical  , intent(in)  :: ldabort, ldenforce
INTEGER(KIND=JPIM), intent(out) :: kvhandle
END SUBROUTINE addviewdb
