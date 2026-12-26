// See LICENSE_CELLO file for license and copyright information

/// @file     data_FieldData.hpp
/// @author   James Bordner (jobordner@ucsd.edu)
/// @date     Mon Oct 12 14:38:21 PDT 2009
/// @brief    [\ref Data] Fortran-style array class.

#ifndef DATA_FIELD_DATA_HPP
#define DATA_FIELD_DATA_HPP

// #define TRACE_PADDED_FACE

class FieldData {

  /// @class    FieldData
  /// @ingroup  Data
  /// @brief [\ref Data] Interface between field arrays and low-level
  /// (C/fortran) routines.
  ///
  /// A FieldData stores up to a 4D fortran-like array for
  /// permanently storing 1 or more 3D arrays.  Axes can be permuted,
  /// including the index selecting the array for storing interleaved
  /// arrays.  Temporary fields can be allocated and deallocated as
  /// well, and are stored in a vector of pointers to 3D arrays.  Descriptive
  /// information, such as number of ghost zones, centering, etc.,
  /// are stored in a separate FieldDescr object, for which there is
  /// one per Simulation object (i.e. one per process)

  friend class Data; // required for set_history_()
  friend class Field;
  friend class FieldFace; // required for adjust_alignment_()

public: // interface

  /// Create a new initialized FieldData object
  FieldData(const FieldDescr * = NULL,
            int nx=0, int ny=1, int nz=1) throw();

  /// Deconstructor
  ~FieldData() throw();

  void pup(PUP::er &p) ;

  /// Return dimensions of the given field in the block, without assuming that
  /// it is cell-centered. This always includes ghost zones (regardless of
  /// whether they've been allocated).
  int dimensions(const FieldDescr *, int id_field,
                 int * mx = 0, int * my = 0, int * mz = 0) const throw();
  int attributes(const FieldDescr * field_descr, int id_field,
                 int * mx, int * my, int * mz,
                 int * gx, int * gy, int * gz) const throw()
  {
    field_descr->ghost_depth(id_field,gx,gy,gz);
    return dimensions(field_descr,id_field,mx,my,mz);
  }

  /// Return size of fields on the data, assuming centered (this only includes
  /// the active zone)
  int size(int * nx = 0, int * ny = 0, int * nz = 0) const throw();

  /// Return array for the corresponding field, which may or may not
  /// contain ghosts depending on if they're allocated
  cello_float * values (const FieldDescr *,
                 int id_field, int history=0) throw ();
  cello_float * values (const FieldDescr * field_descr,
                 std::string name, int history=0) throw ()
  { return values (field_descr,field_descr->field_id(name),history); }

#ifdef CONFIG_USE_MFIELDS

  MField & mfield (int id_field) {
    return mfields_[id_field];
  }
  MField & mfield (const FieldDescr * field_descr,
                   const std::string & name_field) {
    return mfields_[field_descr->field_id(name_field)];
  }
  const MField & mfield (int id_field) const {
    return mfields_[id_field];
  }
  const MField & mfield (const FieldDescr * field_descr,
                         const std::string & name_field) const {
    return mfields_[field_descr->field_id(name_field)];
  }
#endif

  /// Return array for the corresponding field, which may or may not
  /// contain ghosts depending on if they're allocated
  const cello_float * values (const FieldDescr *,
                       int id_field, int history=0) const throw ();
  const cello_float * values (const FieldDescr * field_descr,
                       std::string name, int history=0) const throw ()
  { return values (field_descr,field_descr->field_id(name),history); }

  template <class T>
  std::shared_ptr<T[]> values_at (const FieldDescr * field_descr,
                                  int id_field, double time);
  template <class T>
  std::shared_ptr<T[]> values_at (const FieldDescr * field_descr,
                                  std::string name, double time);

  /// Return a CelloView that acts as a view of the corresponding field
  ///
  /// If the field cannot be found the program will abort with an error.
  ///
  /// @tparam T the expected (floating-point) type for the field. If this does
  ///     not match the actual type, the program will abort with an error.
  /// @param field_descr class that stores general field information
  /// @param id_field id specifying the field that is to be loaded
  /// @param choice specifies if ghost zones should be included in the view.
  /// @param history the history index for the specified field
  ///
  /// @returns view of the specified field.
  template<class T>
  CelloView<T, 3> view(const FieldDescr * field_descr, int id_field,
                       ghost_choice choice = ghost_choice::include,
                       int history=0) throw()
  {
    using noconst_T = typename std::remove_cv<T>::type;
    return make_view_<noconst_T>(field_descr, id_field, choice, history, false);
  }

  template<class T>
  CelloView<T, 3> view(const FieldDescr * field_descr, std::string name,
                       ghost_choice choice = ghost_choice::include,
                       int history=0) throw()
  { return view<T>(field_descr, field_descr->field_id(name), choice, history); }

  template<class T>
  CelloView<const T, 3> view(const FieldDescr * field_descr, int id_field,
                             ghost_choice choice = ghost_choice::include,
                             int history=0) const throw()
  {
    return const_cast<FieldData*>(this)->view<T>(field_descr, id_field,
                                                 choice, history);
  }

  template<class T>
  CelloView<const T, 3> view(const FieldDescr * field_descr, std::string name,
                             ghost_choice choice = ghost_choice::include,
                             int history=0) const throw()
  { return view<T>(field_descr, field_descr->field_id(name), choice, history); }

  /// Return array for the corresponding coarse field
  cello_float * coarse_values (const FieldDescr *,
                 int id_field, int history=0) throw ();
  cello_float * coarse_values (const FieldDescr * field_descr,
                 std::string name, int history=0) throw ()
  { return coarse_values (field_descr,field_descr->field_id(name),history); }

  /// Return array for the corresponding coarse field
  const cello_float * coarse_values (const FieldDescr *,
                       int id_field, int history=0) const throw ();
  const cello_float * coarse_values (const FieldDescr * field_descr,
                       std::string name, int history=0) const throw ()
  { return coarse_values (field_descr,field_descr->field_id(name),history); }

  /// Return a CelloView that acts as a view of the corresponding coarse field
  ///
  /// If the coarse field cannot be found the program will abort with an error.
  ///
  /// @tparam T the expected (floating-point) type for the field. If this does
  ///     not match the actual type, the program will abort with an error.
  /// @param field_descr class that stores general field information
  /// @param id_field id specifying the field that is to be loaded
  /// @param history the history index for the specified field
  ///
  /// @returns view of the specified coarse field.
  template<class T>
  CelloView<T, 3> coarse_view(const FieldDescr * field_descr,
                               int id_field, int history=0) throw()
  {
    using noconst_T = typename std::remove_cv<T>::type;
    return make_view_<noconst_T>(field_descr, id_field, ghost_choice::include,
                                 history, true);
  }

  template<class T>
  CelloView<T, 3> coarse_view(const FieldDescr * field_descr,
                               std::string name, int history=0) throw()
  {
    return coarse_view<T>(field_descr, field_descr->field_id(name), history);
  }

  template<class T>
  CelloView<const T, 3> coarse_view(const FieldDescr * field_descr,
                                     int id_field, int history=0) const throw()
  {
    return const_cast<FieldData*>(this)->coarse_view<T>(field_descr, id_field,
                                                        history);
  }

  template<class T>
  CelloView<const T, 3> coarse_view(const FieldDescr * field_descr,
                                     std::string name,
                                     int history=0) const throw()
  { return coarse_view<T>(field_descr, field_descr->field_id(name), history); }

  /// Return array for the corresponding field, which does not contain
  /// ghosts whether they're allocated or not
  cello_float * unknowns (const FieldDescr *,
                   int id_field, int history=0) throw ();
  cello_float * unknowns (const FieldDescr * field_descr,
                   std::string name, int history=0) throw ()
  { return unknowns (field_descr,field_descr->field_id(name),history); }

  const cello_float * unknowns (const FieldDescr *,
                         int id_field, int history=0) const throw ();
  const cello_float * unknowns (const FieldDescr * field_descr,
                         std::string name, int history=0) const throw ()
  { return unknowns (field_descr,field_descr->field_id(name),history); }

  /// Return width of cells along each dimension
  void cell_width(double xm,   double xp,   double * hx,
                  double ym=0, double yp=0, double * hy=0,
                  double zm=0, double zp=0, double * hz=0) const throw ();

  /// Clear specified array(s) to specified value
  void clear ( const FieldDescr *,
               float value = 0.0,
               int id_field_first = -1,
               int id_field_last  = -1) throw();

  void copy ( const FieldDescr *,
              int id_field_src,
              int id_field_dst,
              bool l_ghost = true) throw();

  /// Allocate storage for the permanent fields
  void allocate_permanent(const FieldDescr *,
                          bool allocate_ghosts,
                          bool coalesced = false,
                          bool owns_array = true) throw();

  /// Allocate storage for the temporary fields
  void allocate_temporary(const FieldDescr *, int id) throw ();

#ifdef CONFIG_USE_CUDA

  /// Allocate storage for the permanent fields
  void gpu_allocate_permanent(const FieldDescr *) throw();

  /// Allocate storage for the temporary fields
  void gpu_allocate_temporary(const FieldDescr *, int id) throw ();

#endif /* CONFIG_USE_CUDA */

  /// Allocate storage for coarse padded array
  void allocate_coarse(const FieldDescr *) throw();
  /// Allocate storage for a coarse padded array
  void allocate_coarse(const FieldDescr *, int id) throw();

  /// Reallocate storage for the field data, e.g. when changing
  /// from ghosts to non-ghosts [ costly for large blocks ]
  void reallocate_permanent(const FieldDescr * ,
                            bool ghosts_allocated) throw();

  /// Deallocate storage for the permanent fields
  void deallocate_permanent() throw();

  /// Deallocate storage for the temporary fields or field
  void deallocate_temporary(const FieldDescr *) throw();
  void deallocate_temporary(const FieldDescr *, int id) throw ();

  /// Deallocate storage for the coarse fields or field
  void deallocate_coarse() throw ();
  void deallocate_coarse(int id) throw ();

  /// Return whether ghost cells are allocated or not.
  bool ghosts_allocated() const throw ()
  {  return ghosts_allocated_; }

  /// Return the number of elements allocated along each axis of the
  /// coarse field
  int  coarse_dimensions
  (const FieldDescr *, int id_field, int *mx=0, int *my=0, int *mz=0) const throw();

  void png (const FieldDescr *,
            const std::string & file_name,
            int id_field, int nx, int ny,
            bool include_ghost = false,
            double min=0.0, double max=0.0);

  //----------------------------------------------------------------------
  // History operations
  //----------------------------------------------------------------------

  /// Copy "current" fields to "old" fields
  void save_history (const FieldDescr *, double time);

  /// Initialize "current" fields to given time
  void init_history_time (const FieldDescr *, double time)
  {
    history_time_[0] = time;
  }

  /// Return time for given history
  double history_time (const FieldDescr * field_descr, int ih) const
  {
    const int nh = field_descr->num_history();
    return (0 <= ih && ih <= nh) ? history_time_[ih] : 0.0;
  }

  //----------------------------------------------------------------------
  // Units operations
  //----------------------------------------------------------------------

  /// scale the field to cgs units given the unit scaling factor
  /// if it's already in cgs, then leave as-is
  /// except if it's in cgs but the scaling factor has changed (e.g. due to
  /// expansion) then adjust for the new scaling factor
  void units_scale_cgs (const FieldDescr *, int id, double amount);

  /// convert the field to "code units" given the unit scaling factor
  /// if it's already in code units, leave it as-is
  /// warning if scaling factor has changed
  void units_scale_code (const FieldDescr *, int id, double amount);

  /// Return the current scaling factor of the given Field
  /// 1.0 if in code units, or the scaling factor if in cgs
  double units_scaling (const FieldDescr *, int id);

  //--------------------------------------------------

  /// Return the number of bytes required to serialize the data object
  int data_size (FieldDescr * field_descr) const;

  /// Serialize the object into the provided empty memory buffer.
  /// Returns the next open position in the buffer to simplify
  /// serializing multiple objects in one buffer.
  char * save_data (FieldDescr * field_descr, char * buffer) const;

  /// Restore the object from the provided initialized memory buffer data.
  /// Returns the next open position in the buffer to simplify
  /// serializing multiple objects in one buffer.
  char * load_data (FieldDescr * field_descr, char * buffer);

  //--------------------------------------------------
  // FieldMsg Message packing and unpacking
  //--------------------------------------------------

  FieldMsg * pack_field_msg_
  (FieldDescr * field_descr,
   int index_field, int refresh_type, int level,
   int index_prolong, int index_restrict, int ic3[3]);

  void unpack_field_msg_
  (FieldDescr * field_descr,
   FieldMsg *, int index_field, int refresh_type, int level,
   int index_prolong, int index_restrict);

  //--------------------------------------------------
private: // functions
  //--------------------------------------------------

  /// (Re-)initialize temporary fields for history
  void set_history_ (const FieldDescr * field_descr);

  /// Allocate (more) units_scaling_ array values
  void units_allocate_ (int n)
  {
    int i=units_scaling_.size();
    if (i < n+1) {
      units_scaling_.resize(n+1);
      for (; i<n+1; i++) {
        units_scaling_[i] = 1.0;
      }
    }
  }

  template<class T>
  CelloView<T, 3> make_view_
  (const FieldDescr * field_descr,
   int id_field, ghost_choice choice,
   int index_history,  bool coarse) throw();

private: // attributes

  /// Size of fields, assuming centered
  int size_[3];

#ifdef CONFIG_USE_MFIELDS
  std::vector< MField > mfields_;
#else
  /// Array of permanent fields
  std::vector< std::vector<cello_float> > array_permanent_;
  /// Whether permanent fields have been modified
  std::vector < int > array_permanent_modified_;
#endif


  /// Whether temporary fields have been modified
  std::vector< std::vector<cello_float> > array_temporary_;
  /// Whether temporary fields have been modified
  std::vector < int > array_temporary_modified_;

#ifdef CONFIG_USE_CUDA
  /// GPU index owning GPU data when multiple GPU's are present
  int gpu_index_;

  /// Array of permanent GPU fields
  std::vector< cello_float * > gpu_array_permanent_;
  /// Whether GPU permanent field have been modified
  std::vector < int > gpu_array_permanent_modified_;

  /// Array of GPU temporary fields
  std::vector< cello_float * > gpu_array_temporary_;
  /// Whether GPU temporary fields have been modified
  std::vector < int > gpu_array_temporary_modified_;

#endif /* CONFIG_USE_CUDA */

  /// Length of allocated coarse fields
  std::vector<int> coarse_dimensions_;

  /// Coarse fields with one ghost zone for padded Prolong
  /// (CPU only)
  std::vector< std::vector<cello_float> > array_coarse_;

  /// Whether ghost values are allocated or not
  bool ghosts_allocated_;

  /// Temporary field id's used for history.  May be permuted
  /// wrt FieldDescr when copying generations.  Initialized from
  /// FieldDescr copy
  std::vector<int> history_id_;

  /// Saved times for history fields [ip]
  std::vector<double> history_time_;

  /// Current scaling of each field
  std::vector<double> units_scaling_;

  /// Whether the associated block owns its own data or not
  bool owns_array_;

  /// Whether the array is coalesced (sized for all child blocks) or
  /// not
  bool coalesced_array_;

  //--------------------------------------------------

};

#endif /* DATA_FIELD_DATA_HPP */
