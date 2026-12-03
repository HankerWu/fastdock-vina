/*

   Copyright (c) 2006-2010, The Scripps Research Institute

   Licensed under the Apache License, Version 2.0 (the "License");
   you may not use this file except in compliance with the License.
   You may obtain a copy of the License at

       http://www.apache.org/licenses/LICENSE-2.0

   Unless required by applicable law or agreed to in writing, software
   distributed under the License is distributed on an "AS IS" BASIS,
   WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
   See the License for the specific language governing permissions and
   limitations under the License.

   Author: Dr. Oleg Trott <ot14@columbia.edu>, 
           The Olson Lab, 
           The Scripps Research Institute

*/

// Modified for FastDock Vina: report delayed errors when an output is closed.

#ifndef VINA_FILE_H
#define VINA_FILE_H

#include <set>
#include <sys/stat.h>

#include <boost/filesystem/fstream.hpp>
#include <boost/filesystem/operations.hpp>
#include "common.h"

using file_identity = std::pair<dev_t, ino_t>;

// Follow symlinks and recognize hard links to the same existing file.
inline bool get_file_identity(const path& name, file_identity& result) {
	struct stat info;
	if (::stat(name.c_str(), &info) != 0) return false;
	result = {info.st_dev, info.st_ino};
	return true;
}

struct file_error {
	path name;
	bool in;
	bool open_failed;
	file_error(const path& name_, bool in_, bool open_failed_ = true)
		: name(name_), in(in_), open_failed(open_failed_) {}

	void describe(std::ostream& out) const {
		out << "\n\nError: could not ";
		if (open_failed)
			out << "open \"" << name.string() << "\" for " << (in ? "reading" : "writing");
		else
			out << (in ? "read \"" : "write \"") << name.string() << '\"';
		out << ".\n";
	}
};

// Existing files are compared by inode. For a destination that has yet to be
// created, follow dangling links and compare the resolved pathname.
class file_destinations {
public:
	bool insert(const path& name, bool compare_missing = true) {
		file_identity identity;
		if (get_file_identity(name, identity))
			return existing.insert(identity).second;
		if (!compare_missing) return true;
		auto destination = resolve_missing(name);
		if (destination.empty()) throw file_error(name, false);
		return missing.insert(std::move(destination)).second;
	}

	bool has_existing() const { return !existing.empty(); }

	bool contains_existing(const path& name) const {
		file_identity identity;
		return !existing.empty() && get_file_identity(name, identity) && existing.count(identity) != 0;
	}

	bool contains(const path& name) const {
		file_identity identity;
		if (get_file_identity(name, identity))
			return existing.count(identity) != 0;
		return !missing.empty() && missing.count(resolve_missing(name)) != 0;
	}

private:
	static path resolve_missing(path name) {
		namespace fs = boost::filesystem;
		name = fs::absolute(name);
		for (unsigned links = 0; fs::is_symlink(fs::symlink_status(name)); ++links) {
			if (links == 40) return {};
			const auto target = fs::read_symlink(name);
			name = target.is_absolute() ? target : name.parent_path() / target;
		}
		boost::system::error_code error;
		auto parent = fs::canonical(name.parent_path(), error);
		if (error) return {};
		return parent / name.filename();
	}

	std::set<file_identity> existing;
	std::set<path> missing;
};

struct ifile : public boost::filesystem::ifstream { // never use ifstream pointer to destroy ifile - no virtual destructors, possibly
	ifile(const path& name) : boost::filesystem::ifstream(name) {
		if(!(*this))
			throw file_error(name, true);
	}
	ifile(const path& name, std::ios_base::openmode mode) : boost::filesystem::ifstream(name, mode) {
		if(!(*this))
			throw file_error(name, true);
	}
};

struct ofile : public boost::filesystem::ofstream {
	const path filename;
	ofile(const path& name) : boost::filesystem::ofstream(name), filename(name) {
		if(!(*this))
			throw file_error(name, false);
	}
	ofile(const path& name, std::ios_base::openmode mode) : boost::filesystem::ofstream(name, mode), filename(name) {
		if(!(*this))
			throw file_error(name, false);
	}
	void finish() {
		close();
		if (!*this)
			throw file_error(filename, false, false);
	}
};

#endif
