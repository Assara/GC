#pragma once
#include "IO/File.hpp"
#include <concepts>
#include <cstdint>

#include <boost/multiprecision/cpp_int.hpp>
#include <boost/rational.hpp>

#include <ostream>
#include <random>
#include "IO/Error.hpp"
#include <string>
#include <type_traits>

class Q {
public:
	using arbInt = boost::multiprecision::cpp_int;
	using serialized_value_type = std::pair<arbInt, arbInt>;
	using Storage = boost::rational<arbInt>;

    static bool parse_integer(std::string_view text, arbInt& value) {
        if(text.empty())return false;
        bool negative=text.front()=='-';
        if(negative || text.front()=='+')text.remove_prefix(1);
        if(text.empty())return false;
        arbInt result=0;
        for(char digit:text){if(digit<'0' || digit>'9')return false;result=result*10+(digit-'0');}
        value=negative?-result:result;return true;
    }
    static bool parse_text(std::string_view text,Q& value) {
        auto slash=text.find('/');arbInt numerator,denominator=1;
        if(!parse_integer(text.substr(0,slash),numerator))return false;
        if(slash!=std::string_view::npos && (!parse_integer(text.substr(slash+1),denominator) || denominator==0))return false;
        value=Q(numerator,denominator);return true;
    }

private:
	Storage value_;

	static Storage make_storage(arbInt numerator, arbInt denominator) {
		if (denominator == 0) {
			gc_io::fail("division by zero");
		}
		if (denominator < 0) {
			numerator = -numerator;
			denominator = -denominator;
		}
		return Storage(std::move(numerator), std::move(denominator));
	}

public:
	constexpr Q() : value_(0) {}

	template <class T, std::enable_if_t<std::is_integral_v<T>, int> = 0>
	/* not explicit */ Q(T x) : value_(static_cast<long long>(x)) {}

	Q(const arbInt& numerator) : value_(numerator) {}

	Q(const arbInt& numerator, const arbInt& denominator)
		: value_(make_storage(numerator, denominator)) {}

	Q(const serialized_value_type& serialized)
		: Q(serialized.first, serialized.second) {}

	explicit Q(const Storage& x) : value_(x) {}

	static constexpr std::uint32_t characteristic() { return 0; }
	static constexpr std::uint32_t serialized_value_size_hint() { return 0; }
	static std::string name() { return "Q"; }
	template<class Random>
	static Q sample(Random& rng) {
		std::uniform_int_distribution<int> dist(-1024, 1024);
		int value = 0;
		while (value == 0) {
			value = dist(rng);
		}
		return Q{value};
	}

	const Storage& raw() const { return value_; }
	serialized_value_type value() const {
		return {value_.numerator(), value_.denominator()};
	}
	const arbInt& numerator() const { return value_.numerator(); }
	const arbInt& denominator() const { return value_.denominator(); }

	explicit operator bool() const { return value_ != 0; }

	friend bool operator==(const Q& a, const Q& b) { return a.value_ == b.value_; }
	friend bool operator!=(const Q& a, const Q& b) { return a.value_ != b.value_; }

	Q operator-() const { return Q(-value_); }

	Q operator+(const Q& o) const { return Q(value_ + o.value_); }
	Q& operator+=(const Q& o) {
		value_ += o.value_;
		return *this;
	}

	Q operator-(const Q& o) const { return Q(value_ - o.value_); }
	Q& operator-=(const Q& o) {
		value_ -= o.value_;
		return *this;
	}

	Q operator*(const Q& o) const { return Q(value_ * o.value_); }
	Q& operator*=(const Q& o) {
		value_ *= o.value_;
		return *this;
	}

	// Exact signed-byte overloads; larger integers retain field conversion.
	template <std::same_as<std::int8_t> Small>
	Q operator*(Small scalar) const { return *this * Q{scalar}; }

	template <std::same_as<std::int8_t> Small>
	friend Q operator*(Small scalar, const Q& value) { return value * scalar; }

	template <std::same_as<std::int8_t> Small>
	Q& operator*=(Small scalar) { return *this = *this * scalar; }

	Q operator/(const Q& o) const {
		if (o.value_ == 0) {
			gc_io::fail("division by zero");
		}
		return Q(value_ / o.value_);
	}
	Q& operator/=(const Q& o) {
		return *this = *this / o;
	}

	Q inv() const {
		if (value_ == 0) {
			gc_io::fail("division by zero");
		}
		return Q(value_.denominator(), value_.numerator());
	}

	static void write_serialized_value(gc_io::output& out, const serialized_value_type& value) {
		write_arb_int(out, value.first);
		write_arb_int(out, value.second);
	}

	static bool read_serialized_value(gc_io::input& in, serialized_value_type& value) {
		return read_arb_int(in, value.first) && read_arb_int(in, value.second);
	}

	static void write_value(gc_io::output& out, const Q& value) {
		write_serialized_value(out, value.value());
	}

	static bool read_value(gc_io::input& in, Q& value) {
		serialized_value_type storage{};
		if (!read_serialized_value(in, storage)) {
			return false;
		}
		value = Q{storage};
		return true;
	}

private:
	static void write_arb_int(gc_io::output& out, const arbInt& value) {
		const std::string text = value.convert_to<std::string>();
		const std::uint64_t size = static_cast<std::uint64_t>(text.size());
		out.write(reinterpret_cast<const char*>(&size), sizeof(size));
		out.write(text.data(), static_cast<std::size_t>(text.size()));
	}

	static bool read_arb_int(gc_io::input& in, arbInt& value) {
		std::uint64_t size = 0;
		in.read(reinterpret_cast<char*>(&size), sizeof(size));
		if (!in) {
			return false;
		}
		std::string text(size, '\0');
		in.read(text.data(), static_cast<std::size_t>(text.size()));
		if (!in) {
			return false;
		}
		return parse_integer(text, value);
	}
};

inline std::ostream& operator<<(std::ostream& os, const Q& q) {
	os << q.numerator();
	if (q.denominator() != 1) {
		os << "/" << q.denominator();
	}
	return os;
}
