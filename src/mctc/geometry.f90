! This file is part of mctc-lib.
!
! Licensed under the Apache License, Version 2.0 (the "License");
! you may not use this file except in compliance with the License.
! You may obtain a copy of the License at
!
!     http://www.apache.org/licenses/LICENSE-2.0
!
! Unless required by applicable law or agreed to in writing, software
! distributed under the License is distributed on an "AS IS" BASIS,
! WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
! See the License for the specific language governing permissions and
! limitations under the License.

!> Molecular geometry in atomic units.
!>
!> All operations use Cartesian coordinates as supplied, without periodic
!> images. Transformations change only the coordinates. 
module mctc_geometry
   use mctc_data, only : get_atomic_mass
   use mctc_env, only : wp
   use mctc_io, only : structure_type
   use mctc_io_math, only : eigvec_3x3, matdet_3x3
   implicit none
   private

   public :: get_center_of_geometry, get_center_of_mass, get_radius_of_gyration
   public :: get_inertia_tensor, get_principal_moments, get_principal_axes
   public :: translate, rotate, align_to_principal_axes, is_linear, is_planar
   public :: get_bounding_box, get_extent, get_displacement, get_distance
   public :: get_distance_matrix

   !> Default root mean square deviation from a line or plane in Bohr
   real(wp), parameter :: shape_tol = 1.0e-6_wp


contains


!> Arithmetic mean of the atomic positions
pure function get_center_of_geometry(mol) result(center)

   !> Molecular structure
   type(structure_type), intent(in) :: mol

   real(wp) :: center(3)

   call get_properties(mol, center, weighted=.false.)

end function get_center_of_geometry


!> Center of mass in Bohr
pure function get_center_of_mass(mol, masses) result(center)

   !> Molecular structure
   type(structure_type), intent(in) :: mol

   !> Optional nonnegative per-atom weights in place of the element masses
   real(wp), intent(in), optional :: masses(:)

   real(wp) :: center(3)

   call get_properties(mol, center, weighted=.true., masses=masses)

end function get_center_of_mass


!> Inertia tensor about the center of mass
pure function get_inertia_tensor(mol, masses) result(tensor)

   !> Molecular structure
   type(structure_type), intent(in) :: mol

   !> Optional nonnegative per-atom weights in place of the element masses
   real(wp), intent(in), optional :: masses(:)

   real(wp) :: tensor(3, 3), center(3)

   call get_properties(mol, center, .true., masses, tensor)

end function get_inertia_tensor


!> Mass-weighted root mean square distance from the center of mass in Bohr
pure function get_radius_of_gyration(mol, masses) result(radius)

   !> Molecular structure
   type(structure_type), intent(in) :: mol

   !> Optional nonnegative per-atom weights in place of the element masses
   real(wp), intent(in), optional :: masses(:)

   real(wp) :: radius, center(3), tensor(3, 3), total

   call get_properties(mol, center, .true., masses, tensor, total)
   radius = 0.0_wp
   if (total > 0.0_wp) then
      radius = sqrt(0.5_wp * (tensor(1, 1) + tensor(2, 2) + tensor(3, 3)) / total)
   end if

end function get_radius_of_gyration


!> Accumulate central moments using one weight per species or per atom.
pure subroutine get_properties(mol, center, weighted, masses, tensor, total_mass)

   !> Molecular structure
   type(structure_type), intent(in) :: mol

   !> Weighted center
   real(wp), intent(out) :: center(3)

   !> Use atomic masses instead of unit weights
   logical, intent(in) :: weighted

   !> Optional nonnegative per-atom weights in place of the element masses
   real(wp), intent(in), optional :: masses(:)

   !> Inertia tensor about the weighted center
   real(wp), intent(out), optional :: tensor(3, 3)

   !> Sum of weights
   real(wp), intent(out), optional :: total_mass

   real(wp) :: species(mol%nid), weight, total, origin(3), offset(3), r(3)
   integer :: iat, isp

   if (present(masses)) then
      if (size(masses) /= mol%nat) then
        error stop "Number of masses does not match number of atoms"
      end if
      if (.not.all(masses >= 0.0_wp)) then
        error stop "Atomic masses must be nonnegative"
      end if
   end if

   species = 1.0_wp
   if (weighted .and. .not.present(masses)) then
      do isp = 1, mol%nid
         if (mol%num(isp) == 1 .and. &
            & any(adjustl(mol%sym(isp)) == ["D", "d", "T", "t"])) then
            species(isp) = get_atomic_mass(mol%sym(isp))
         else
            species(isp) = get_atomic_mass(mol%num(isp))
         end if
      end do
   end if

   ! Use a local origin in both passes to avoid loss of precision far from zero.
   origin = 0.0_wp
   if (mol%nat > 0) origin = mol%xyz(:, 1)
   offset = 0.0_wp
   total = 0.0_wp
   do iat = 1, mol%nat
      weight = species(mol%id(iat))
      if (present(masses)) weight = masses(iat)
      total = total + weight
      offset = offset + weight * (mol%xyz(:, iat) - origin)
   end do
   if (present(total_mass)) total_mass = total
   center = 0.0_wp
   if (total > 0.0_wp) then
      offset = offset / total
      center = origin + offset
   end if

   if (.not.present(tensor)) return

   tensor = 0.0_wp
   do iat = 1, mol%nat
      weight = species(mol%id(iat))
      if (present(masses)) weight = masses(iat)
      r = (mol%xyz(:, iat) - origin) - offset
      tensor(1, 1) = tensor(1, 1) + weight * (r(2)**2 + r(3)**2)
      tensor(2, 2) = tensor(2, 2) + weight * (r(1)**2 + r(3)**2)
      tensor(3, 3) = tensor(3, 3) + weight * (r(1)**2 + r(2)**2)
      tensor(1, 2) = tensor(1, 2) - weight * r(1) * r(2)
      tensor(1, 3) = tensor(1, 3) - weight * r(1) * r(3)
      tensor(2, 3) = tensor(2, 3) - weight * r(2) * r(3)
   end do
   tensor(2, 1) = tensor(1, 2)
   tensor(3, 1) = tensor(1, 3)
   tensor(3, 2) = tensor(2, 3)

end subroutine get_properties


!> Principal moments of inertia in ascending order
pure function get_principal_moments(mol, masses) result(moments)

   !> Molecular structure
   type(structure_type), intent(in) :: mol

   !> Optional nonnegative per-atom weights in place of the element masses
   real(wp), intent(in), optional :: masses(:)

   real(wp) :: moments(3), axes(3, 3)

   call get_principal_axes(mol, axes, moments, masses)

end function get_principal_moments


!> Compute a right-handed principal frame about the center of mass.
!> Signs and the choice of axes within degenerate subspaces are arbitrary.
pure subroutine get_principal_axes(mol, axes, moments, masses, center)

   !> Molecular structure
   type(structure_type), intent(in) :: mol

   !> Orthonormal columns in order of increasing moment
   real(wp), intent(out) :: axes(3, 3)

   !> Principal moments of inertia
   real(wp), intent(out), optional :: moments(3)

   !> Optional nonnegative per-atom weights in place of the element masses
   real(wp), intent(in), optional :: masses(:)

   !> Center of mass in the original frame
   real(wp), intent(out), optional :: center(3)

   real(wp) :: tensor(3, 3), origin(3)

   call get_properties(mol, origin, .true., masses, tensor)
   call principal_frame(tensor, axes, moments)
   if (present(center)) center = origin

end subroutine get_principal_axes


!> Resolve nearly equal moments in the plane normal to the isolated axis.
pure subroutine principal_frame(tensor, axes, moments)

   !> Symmetric inertia tensor
   real(wp), intent(in) :: tensor(3, 3)

   !> Right-handed principal frame
   real(wp), intent(out) :: axes(3, 3)

   !> Ordered moments
   real(wp), intent(out), optional :: moments(3)

   real(wp) :: a(3, 3), work(3, 3), values(3), u(3), v(3), au(3), av(3)
   real(wp) :: mean, scale, angle, c, s, diff, off
   logical :: reverse
   integer :: i

   ! The analytical solver finds the lowest eigenvector first. Put the
   ! better separated end of the spectrum first, even for an oblate top.
   mean = (tensor(1, 1) + tensor(2, 2) + tensor(3, 3)) / 3.0_wp
   a = tensor
   do i = 1, 3
      a(i, i) = a(i, i) - mean
   end do
   scale = maxval(abs(a))
   if (scale > tiny(1.0_wp)) a = a / scale
   reverse = matdet_3x3(a) > 0.0_wp
   if (reverse) a = -a
   work = a
   call eigvec_3x3(work, values, axes)

   ! The trigonometric eigenvalues lose accuracy near a double root.
   ! Diagonalize the remaining 2x2 block with a plane rotation instead.
   u = axes(:, 2)
   v = axes(:, 3)
   au = matmul(a, u)
   av = matmul(a, v)
   diff = dot_product(v, av) - dot_product(u, au)
   off = -2.0_wp * dot_product(u, av)
   if (abs(off) > epsilon(1.0_wp) .or. diff < 0.0_wp) then
      angle = 0.5_wp * atan2(off, diff)
      c = cos(angle)
      s = sin(angle)
      axes(:, 2) = c * u + s * v
      axes(:, 3) = c * v - s * u
   end if
   if (reverse) then
      u = axes(:, 1)
      axes(:, 1) = axes(:, 3)
      axes(:, 3) = -u
   end if
   if (present(moments)) then
      do i = 1, 3
         u = axes(:, i)
         moments(i) = max(0.0_wp, dot_product(u, matmul(tensor, u)))
      end do
   end if

end subroutine principal_frame


!> Translate all atomic positions by the same vector.
pure subroutine translate(mol, shift)

   !> Molecular structure
   type(structure_type), intent(inout) :: mol

   !> Cartesian translation in Bohr
   real(wp), intent(in) :: shift(3)

   integer :: iat

   do iat = 1, mol%nat
      mol%xyz(:, iat) = mol%xyz(:, iat) + shift
   end do

end subroutine translate


!> Apply an active rotation to Cartesian column vectors.
pure subroutine rotate(mol, rotation, origin)

   !> Molecular structure
   type(structure_type), intent(inout) :: mol

   !> Proper orthogonal rotation matrix
   real(wp), intent(in) :: rotation(3, 3)

   !> Fixed point of the rotation, defaults to the coordinate origin
   real(wp), intent(in), optional :: origin(3)

   real(wp) :: pivot(3)
   integer :: iat

   pivot = 0.0_wp
   if (present(origin)) pivot = origin
   do iat = 1, mol%nat
      mol%xyz(:, iat) = pivot + matmul(rotation, mol%xyz(:, iat) - pivot)
   end do

end subroutine rotate


!> Move the center of mass to zero and express positions in the principal frame.
pure subroutine align_to_principal_axes(mol, masses)

   !> Molecular structure
   type(structure_type), intent(inout) :: mol

   !> Optional nonnegative per-atom weights in place of the element masses
   real(wp), intent(in), optional :: masses(:)

   real(wp) :: axes(3, 3), center(3)

   call get_principal_axes(mol, axes, masses=masses, center=center)
   call translate(mol, -center)
   axes = transpose(axes)
   call rotate(mol, axes)

end subroutine align_to_principal_axes


!> Are the atoms within the RMS tolerance of their best-fit line?
pure logical function is_linear(mol, tol)

   !> Molecular structure
   type(structure_type), intent(in) :: mol

   !> Absolute RMS tolerance in Bohr, default 1e-6
   real(wp), intent(in), optional :: tol

   is_linear = fits_subspace(mol, 1, tol)

end function is_linear


!> Are the atoms within the RMS tolerance of their best-fit plane?
pure logical function is_planar(mol, tol)

   !> Molecular structure
   type(structure_type), intent(in) :: mol

   !> Absolute RMS tolerance in Bohr, default 1e-6
   real(wp), intent(in), optional :: tol

   is_planar = fits_subspace(mol, 2, tol)

end function is_planar


!> Fit a line or plane with equal weight for each atom.
pure logical function fits_subspace(mol, ndim, tol) result(fits)

   !> Molecular structure
   type(structure_type), intent(in) :: mol

   !> Dimension of the fitted subspace
   integer, intent(in) :: ndim

   !> Absolute RMS tolerance in Bohr
   real(wp), intent(in), optional :: tol

   real(wp) :: center(3), tensor(3, 3), axes(3, 3), r(3)
   real(wp) :: threshold, residual
   integer :: iat, k

   fits = .true.
   if (mol%nat <= ndim + 1) return

   threshold = shape_tol
   if (present(tol)) threshold = tol
   call get_properties(mol, center, weighted=.false., tensor=tensor)
   call principal_frame(tensor, axes)

   ! Project directly to avoid subtracting nearly equal moments.
   residual = 0.0_wp
   do iat = 1, mol%nat
      r = mol%xyz(:, iat) - center
      do k = ndim + 1, 3
         residual = residual + dot_product(r, axes(:, k))**2
      end do
   end do
   fits = residual <= mol%nat * threshold**2

end function fits_subspace


!> Axis-aligned bounding box of the atomic centers in Bohr
pure subroutine get_bounding_box(mol, lower, upper)

   !> Molecular structure
   type(structure_type), intent(in) :: mol

   !> Minimum coordinate along each axis
   real(wp), intent(out) :: lower(3)

   !> Maximum coordinate along each axis
   real(wp), intent(out) :: upper(3)

   integer :: iat

   lower = 0.0_wp
   if (mol%nat > 0) lower = mol%xyz(:, 1)
   upper = lower
   do iat = 2, mol%nat
      lower = min(lower, mol%xyz(:, iat))
      upper = max(upper, mol%xyz(:, iat))
   end do

end subroutine get_bounding_box


!> Side lengths of the axis-aligned bounding box in Bohr
pure function get_extent(mol) result(extent)

   !> Molecular structure
   type(structure_type), intent(in) :: mol

   real(wp) :: extent(3), lower(3), upper(3)

   call get_bounding_box(mol, lower, upper)
   extent = upper - lower

end function get_extent


!> Cartesian displacement r_i - r_j in Bohr
pure function get_displacement(mol, iat, jat) result(rij)

   !> Molecular structure
   type(structure_type), intent(in) :: mol

   !> Target atom index
   integer, intent(in) :: iat

   !> Origin atom index
   integer, intent(in) :: jat

   real(wp) :: rij(3)

   rij = mol%xyz(:, iat) - mol%xyz(:, jat)

end function get_displacement


!> Euclidean distance between two atoms in Bohr
pure function get_distance(mol, iat, jat) result(distance)

   !> Molecular structure
   type(structure_type), intent(in) :: mol

   !> First atom index
   integer, intent(in) :: iat

   !> Second atom index
   integer, intent(in) :: jat

   real(wp) :: distance, rij(3)

   rij = get_displacement(mol, iat, jat)
   distance = sqrt(dot_product(rij, rij))

end function get_distance


!> Fill a caller-provided symmetric distance matrix in Bohr.
subroutine get_distance_matrix(mol, distances)

   !> Molecular structure
   type(structure_type), intent(in) :: mol

   !> Pair distances of shape (nat, nat), with zero diagonal
   real(wp), intent(out) :: distances(:, :)

   integer :: iat, jat
   real(wp) :: distance

   if (any(shape(distances) /= mol%nat)) then
     error stop "Distance matrix must be of shape (nat, nat)"
   end if

   !$omp parallel do default(none) schedule(static, 1) if(mol%nat > 256) &
   !$omp& shared(mol, distances) private(iat, jat, distance)
   do iat = 1, mol%nat
      distances(iat, iat) = 0.0_wp
      do jat = 1, iat - 1
         distance = get_distance(mol, iat, jat)
         distances(jat, iat) = distance
         distances(iat, jat) = distance
      end do
   end do
   !$omp end parallel do

end subroutine get_distance_matrix


end module mctc_geometry
