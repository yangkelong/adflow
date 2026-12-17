! The flag is local to this instance of the f2py library.
module gpu_bridge
    use, intrinsic :: iso_c_binding
    implicit none
    private
    public :: gpu_enabled, gpu_set_backend
    integer(c_int), save :: enabled = 0
contains
    integer(c_int) function gpu_enabled()
        gpu_enabled=enabled
    end function
    subroutine gpu_set_backend(mode)
        integer, intent(in) :: mode
        enabled=mode
    end subroutine
end module gpu_bridge
