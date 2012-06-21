SUBROUTINE ctxprint(print_it, msg, dbname)
!-- A dummy context print for IFS-independent libodbcore
#include "tsmbkind.h"
implicit none
INTEGER_M       , intent(in) :: print_it
character(len=*), intent(in) :: msg, dbname
END SUBROUTINE ctxprint
