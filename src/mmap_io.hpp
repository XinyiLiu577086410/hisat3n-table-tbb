#pragma once
#include <cassert>
#include <cstddef>
#include <functional>
#include <iostream>
#include <string>
#include <utility>
#include <system_error>

#include <fcntl.h>
#include <sys/types.h>
#include <sys/stat.h>
#include <unistd.h>
#include <string.h>
#include <sys/mman.h>

struct FileFD {
  FileFD(const std::string &file_path)
     : fd_(open(file_path.c_str(), O_RDONLY)) 
  {
    if (fd_ == -1)
      throw std::system_error(errno, std::system_category(), "Failed to open file");
  }
  ~FileFD() {
    if (fd_ >= 0)
      close(fd_);
  }
  int get() const { return fd_; }
private:
  int fd_ = -1;
};

struct MappedFile {
  MappedFile(const std::string &file_path) 
    : fd_(file_path) 
  {
    // Determine the filesize (needed for mmap)
    struct stat sb;
    if (fstat(fd_.get(), &sb) == 1)
      throw std::system_error(errno, std::system_category(), "Failed to read file stats");
    sz_ = sb.st_size;
    std::cerr << "File size: " << sz_ << std::endl;
    begin_ = static_cast<char *>(mmap(NULL, sz_, PROT_READ, MAP_PRIVATE, fd_.get(), 0));
    ptr_ = begin_;
    if (begin_ == MAP_FAILED)
      throw std::system_error(errno, std::system_category(), "Failed to map file to memory");
  }
  
  ~MappedFile() {
    if (begin_ != nullptr)
      munmap(begin_, sz_);
  }


  bool getline(std::string *line) {
    if (!good())
      return false;
    size_t count = sz_ - (ptr_ - begin_);
    char *end = static_cast<char *>(memchr(ptr_, '\n', count));
    if (end == nullptr) {
      *line = std::string(ptr_, count);
      ptr_ += count;
      return true;
    }
    *line = std::string(ptr_, end - ptr_);
    ptr_ = end + 1;
    return true;
  }

  bool good() const {
    return ptr_ < begin_ + sz_;
  }

  size_t tellg() const {
    return ptr_ - begin_;
  }

  void seekg(size_t pos) {
    ptr_ = begin_ + pos;
    if (ptr_ > begin_ + sz_)
      throw std::system_error(EINVAL, std::system_category(), "Seek position out of bounds");
  }

  void clear() {
    return;
  }

private:
  FileFD fd_;
  char  *begin_;
  size_t sz_;
  char  *ptr_;
};