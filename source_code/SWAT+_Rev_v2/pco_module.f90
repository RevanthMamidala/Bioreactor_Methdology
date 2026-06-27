!> pco_module.f90 - Dynamic print control object handler
module pco_module
  implicit none

  type :: output_object
    character(len=32) :: name
    logical :: d = .false., m = .false., y = .false., a = .false.
    logical :: already_read_in = .false.
  end type

  type :: print_control_object
    type(output_object), allocatable :: objects(:)
  contains
    procedure :: set_object_flags
    procedure :: get_object_index
    procedure :: dump_objects
  end type

contains

  subroutine set_object_flags(this, obj_name, tokens)
    class(print_control_object), intent(inout) :: this
    character(len=*), intent(in) :: obj_name
    character(len=90), intent(in) :: tokens(:)
    integer :: i, idx

    idx = this%get_object_index(trim(obj_name))

    if (idx > 0) then
      if (this%objects(idx)%already_read_in) then
        print *, "Error: duplicate object:", trim(obj_name)
        error stop
      end if
    else
      call extend_object_array(this%objects)
      idx = size(this%objects)
      this%objects(idx)%name = trim(obj_name)
    end if

    this%objects(idx)%d = trim(tokens(2)) == "y"
    this%objects(idx)%m = trim(tokens(3)) == "y"
    this%objects(idx)%y = trim(tokens(4)) == "y"
    this%objects(idx)%a = trim(tokens(5)) == "y"
    this%objects(idx)%already_read_in = .true.
  end subroutine

  function get_object_index(this, obj_name) result(idx)
    class(print_control_object), intent(in) :: this
    character(len=*), intent(in) :: obj_name
    integer :: idx, i

    idx = -1
    do i = 1, size(this%objects)
      if (trim(this%objects(i)%name) == trim(obj_name)) then
        idx = i
        return
      end if
    end do
    idx = -1
  end function

  subroutine extend_object_array(arr)
    type(output_object), allocatable, intent(inout) :: arr(:)
    type(output_object), allocatable :: temp(:)

    if (.not. allocated(arr)) then
      allocate(arr(1))
    else
      temp = arr
      allocate(arr(size(temp) + 1))
      arr(1:size(temp)) = temp
    end if
  end subroutine

  subroutine dump_objects(this)
    class(print_control_object), intent(in) :: this
    integer :: i
    print *, "--- OBJECT FLAGS ---"
    do i = 1, size(this%objects)
      print '(A,4L2)', trim(this%objects(i)%name), &
        this%objects(i)%d, this%objects(i)%m, this%objects(i)%y, this%objects(i)%a
    end do
  end subroutine

end module pco_module