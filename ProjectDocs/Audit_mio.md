AUDIT.md
# Tochnog Project Audit Report

## 1. Summary

This report details the findings of a code audit of the Tochnog project, a finite-element analysis program written in C++. The audit focused on detecting memory leaks, inefficiencies and poor coding practices.

## 2. Main Findings

### 2.1. Massive Memory Leaks

Dynamic analysis with Valgrind revealed a memory leak of **17.8 MB** that remains "todavía alcanzables" (`still reachable`) when the program ends. This indicates that allocated memory is not correctly released before the program terminates.

**Root Cause:**

- **Manual memory management:** The project uses `new[]` to allocate memory and `delete[]` to release it, which is error-prone.
- **Lack of a centralized destructor:** Memory is allocated in several parts of the code, but there is no centralized mechanism to guarantee its release. The `db_close()` function appears to be responsible for releasing memory, but it is not called if the program terminates unexpectedly.
- **Abrupt termination:** The `get_new_*` functions in `miscel.cc` call `exit()` if memory allocation fails, which prevents cleanup routines from running and causes memory leaks.

### 2.2. Inefficiencies in Database Management

The project database, managed in `database.cc`, has several inefficiencies:

- **Inefficient array resizing:** The `db_allocate` function resizes database arrays by creating a new array, copying all data from the old one and then deleting the old one. This operation is very costly in performance terms, especially with large data sets.
- **Use of global variables:** The database is managed through global arrays, which makes maintenance, debugging and code reuse difficult.

### 2.3. Poor Coding Practices

- **C style in C++:** The code follows a C-like procedural programming style, with extensive use of arrays and pointers instead of STL containers such as `std::vector` or `std::map`.
- **Lack of encapsulation:** The use of global variables and the absence of classes and objects make the code difficult to understand and maintain.
- **Absence of tests:** The project lacks a test suite, which makes functionality verification and regression detection difficult.

## 3. Recommendations

### 3.1. Implement a Robust Memory Management System

- **Use STL containers:** Replace manually managed arrays with `std::vector` to simplify memory management and avoid leaks.
- **Implement RAII (Resource Acquisition Is Initialization):** Use constructors and destructors to guarantee that resources are released correctly.
- **Avoid `exit()`:** Instead of calling `exit()` when memory allocation fails, throw an exception and handle it appropriately to guarantee that cleanup routines run.

### 3.2. Refactor the Database

- **Create a `Database` class:** Encapsulate database logic in a class to improve organization and maintenance.
- **Optimize array resizing:** If using `std::vector` is not possible, implement an exponential growth strategy for arrays to reduce the number of resizes.

### 3.3. Modernize the Code

- **Adopt a modern C++ style:** Use classes, objects and other C++ features to improve code readability and maintainability.
- **Create a test suite:** Develop a set of unit tests and in
