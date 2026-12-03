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

#ifndef VINA_PARALLEL_PROGRESS_H
#define VINA_PARALLEL_PROGRESS_H

#include <boost/version.hpp>
#if BOOST_VERSION < 107200
#include <boost/progress.hpp>
typedef boost::progress_display boost_progress;
#else
#include <boost/timer/progress_display.hpp>
typedef boost::timer::progress_display boost_progress;
#endif
#include <exception>
#include <functional>
#include <memory>
#include <mutex>

#include "incrementable.h"

struct parallel_progress : public incrementable {
	parallel_progress(unsigned long count, bool display, std::function<void(double)>* callback)
		: callback(callback), count(count) {
		if (display)
			bar = std::make_unique<boost_progress>(count);
	}

	void operator++() override {
		std::lock_guard<std::mutex> lock(mutex);
		if (callback_error)
			std::rethrow_exception(callback_error);
		if (bar)
			++(*bar);
		if (callback) {
			try {
				(*callback)(static_cast<double>(++completed) / count);
			} catch (...) {
				callback_error = std::current_exception();
				throw;
			}
		}
	}

private:
	std::mutex mutex;
	std::unique_ptr<boost_progress> bar;
	std::function<void(double)>* callback;
	std::exception_ptr callback_error;
	unsigned long count;
	unsigned long completed = 0;
};

#endif

