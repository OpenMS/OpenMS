// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Marc Sturm, Clemens Groepl $
// --------------------------------------------------------------------------

#include <OpenMS/DATASTRUCTURES/Param.h>

#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/DATASTRUCTURES/StringUtils.h>

#include <algorithm>
#include <numeric>

namespace OpenMS
{
  namespace
  {
    /// An argument is an option if it starts with '-' and its second character is not a digit (so "-1" is a value)
    bool isOption(const std::string& arg)
    {
      return arg.size() >= 2 && arg[0] == '-' && (arg[1] < '0' || arg[1] > '9');
    }

    bool isStringType(ParamValue::ValueType t)
    {
      return t == ParamValue::STRING_VALUE || t == ParamValue::STRING_LIST;
    }

    bool isIntType(ParamValue::ValueType t)
    {
      return t == ParamValue::INT_VALUE || t == ParamValue::INT_LIST;
    }

    bool isDoubleType(ParamValue::ValueType t)
    {
      return t == ParamValue::DOUBLE_VALUE || t == ParamValue::DOUBLE_LIST;
    }

    /// Human-readable type name used in error messages
    std::string typeName(ParamValue::ValueType t)
    {
      switch (t)
      {
        case ParamValue::STRING_VALUE: return "string";
        case ParamValue::STRING_LIST: return "string list";
        case ParamValue::EMPTY_VALUE: return "empty";
        case ParamValue::INT_VALUE: return "integer";
        case ParamValue::INT_LIST: return "integer list";
        case ParamValue::DOUBLE_VALUE: return "float";
        case ParamValue::DOUBLE_LIST: return "float list";
      }
      return "";
    }

    /// Returns @p prefix with a trailing ':' appended, unless it is empty or already ends with one
    std::string sectionPrefix(std::string prefix)
    {
      if (!prefix.empty())
      {
        StringUtils::ensureLastChar(prefix, ':');
      }
      return prefix;
    }

    /// Everything up to and including the last ':' of @p name ("" if there is none)
    std::string parentPrefix(const std::string& name)
    {
      size_t pos = name.rfind(':');
      return pos == std::string::npos ? std::string() : name.substr(0, pos + 1);
    }

    /**
      Walks @p path (e.g. "a:b:leaf") down from @p node, creating missing subnodes.
      Returns the node that holds the leaf; @p path is reduced to the leaf name.
    */
    Param::ParamNode* descendCreating(Param::ParamNode* node, std::string& path)
    {
      for (size_t pos = path.find(':'); pos != std::string::npos; pos = path.find(':'))
      {
        std::string local_name = path.substr(0, pos);
        Param::ParamNode::NodeIterator it = node->findNode(local_name);
        if (it != node->nodes.end())
        {
          node = &(*it);
        }
        else
        {
          node->nodes.emplace_back(local_name, "");
          node = &(node->nodes.back());
        }
        path.erase(0, pos + 1);
      }
      return node;
    }

    /// Appends @p arg to the string list stored at @p key, creating the entry if needed
    void appendToStringList(Param::ParamNode& root, const std::string& key, const std::string& arg)
    {
      Param::ParamEntry* entry = root.findEntryRecursive(key);
      if (entry == nullptr)
      {
        root.insert(Param::ParamEntry("", std::vector<std::string>{arg}, ""), key);
      }
      else
      {
        std::vector<std::string> sl = entry->value;
        sl.push_back(arg);
        entry->value = sl;
      }
    }
  } // namespace

  //********************************* ParamEntry **************************************
  Param::ParamEntry::ParamEntry() :
    min_float(-std::numeric_limits<double>::max()),
    max_float(std::numeric_limits<double>::max()),
    min_int(-std::numeric_limits<int>::max()),
    max_int(std::numeric_limits<int>::max())
  {
  }

  Param::ParamEntry::ParamEntry(const std::string& n, const ParamValue& v, const std::string& d, const std::vector<std::string>& t) :
    name(n),
    description(d),
    value(v),
    tags(t.begin(), t.end()),
    min_float(-std::numeric_limits<double>::max()),
    max_float(std::numeric_limits<double>::max()),
    min_int(-std::numeric_limits<int>::max()),
    max_int(std::numeric_limits<int>::max())
  {
    //check name
    if (name.contains(':'))
    {
      OPENMS_LOG_ERROR << "Error ParamEntry name must not contain ':' characters!" << std::endl;
    }
  }

  Param::ParamEntry::~ParamEntry() = default;

  bool Param::ParamEntry::isValid(std::string& message) const
  {
    const auto invalid_string = [&](const std::string& str_value)
    {
      message = "Invalid string parameter value '" + str_value + "' for parameter '" + name + "' given! Valid values are: '" + StringUtils::concatenate(valid_strings, ",") + "'.";
      return false;
    };
    const auto is_valid_string = [&](const auto& str_value)
    {
      return std::find(valid_strings.begin(), valid_strings.end(), str_value) != valid_strings.end();
    };
    const auto check_int = [&](int v)
    {
      if ((min_int != -std::numeric_limits<int>::max() && v < min_int) || (max_int != std::numeric_limits<int>::max() && v > max_int))
      {
        message = "Invalid integer parameter value '" + std::to_string(v) + "' for parameter '" + name + "' given! The valid range is: [" + std::to_string(min_int) + ":" + std::to_string(max_int) + "].";
        return false;
      }
      return true;
    };
    const auto check_double = [&](double v)
    {
      if ((min_float != -std::numeric_limits<double>::max() && v < min_float) || (max_float != std::numeric_limits<double>::max() && v > max_float))
      {
        message = "Invalid double parameter value '" + std::to_string(v) + "' for parameter '" + name + "' given! The valid range is: [" + std::to_string(min_float) + ":" + std::to_string(max_float) + "].";
        return false;
      }
      return true;
    };
    // do not check restrictions on file names for now
    const bool is_file = tags.count("input file") || tags.count("output file");

    switch (value.valueType())
    {
      case ParamValue::STRING_VALUE:
        if (!valid_strings.empty() && !is_valid_string(value) && !is_file && !tags.count("output prefix"))
        {
          return invalid_string(value.toString());
        }
        return true;
      case ParamValue::STRING_LIST:
        if (!valid_strings.empty() && !is_file)
        {
          const std::vector<std::string> ls_value = value;
          for (const std::string& str_value : ls_value)
          {
            if (!is_valid_string(str_value))
            {
              return invalid_string(str_value);
            }
          }
        }
        return true;
      case ParamValue::INT_VALUE:
        return check_int(value);
      case ParamValue::INT_LIST:
      {
        const std::vector<int> ls_value = value;
        return std::all_of(ls_value.begin(), ls_value.end(), check_int);
      }
      case ParamValue::DOUBLE_VALUE:
        return check_double(value);
      case ParamValue::DOUBLE_LIST:
      {
        const std::vector<double> ls_value = value;
        return std::all_of(ls_value.begin(), ls_value.end(), check_double);
      }
      default:
        return true;
    }
  }

  bool Param::ParamEntry::isBool() const
  {
    if (value.valueType() != ParamValue::STRING_VALUE || valid_strings.size() != 2)
    {
      return false;
    }
    return (valid_strings[0] == "true" && valid_strings[1] == "false") ||
           (valid_strings[0] == "false" && valid_strings[1] == "true");
  }

  bool Param::ParamEntry::operator==(const ParamEntry& rhs) const
  {
    return name == rhs.name && value == rhs.value;
  }

  //********************************* ParamNode **************************************
  Param::ParamNode::ParamNode() = default;

  Param::ParamNode::ParamNode(const std::string& n, const std::string& d) :
    name(n),
    description(d)
  {
      if (name.contains(':'))
      {
        OPENMS_LOG_WARN << "Error ParamNode name must not contain ':' characters!\n";
      }
  }

  Param::ParamNode::~ParamNode() = default;

  bool Param::ParamNode::operator==(const ParamNode& rhs) const
  {
    if (name != rhs.name || entries.size() != rhs.entries.size() || nodes.size() != rhs.nodes.size())
    {
      return false;
    }
    //order of sections / entries should not matter
    for (size_t i = 0; i < entries.size(); ++i)
    {
      if (find(rhs.entries.begin(), rhs.entries.end(), entries[i]) == rhs.entries.end())
      {
        return false;
      }
    }
    for (size_t i = 0; i < nodes.size(); ++i)
    {
      if (find(rhs.nodes.begin(), rhs.nodes.end(), nodes[i]) == rhs.nodes.end())
      {
        return false;
      }
    }

    return true;
  }

  Param::ParamNode::EntryIterator Param::ParamNode::findEntry(const std::string& local_name)
  {
    return std::find_if(entries.begin(), entries.end(), [&](const ParamEntry& e) { return e.name == local_name; });
  }

  Param::ParamNode::NodeIterator Param::ParamNode::findNode(const std::string& local_name)
  {
    return std::find_if(nodes.begin(), nodes.end(), [&](const ParamNode& n) { return n.name == local_name; });
  }

  Param::ParamNode* Param::ParamNode::findParentOf(const std::string& local_name)
  {
    size_t pos = local_name.find(':');
    if (pos != std::string::npos) //several subnodes to browse through
    {
      NodeIterator it = findNode(local_name.substr(0, pos));
      if (it == nodes.end()) //subnode not found
      {
        return nullptr;
      }
      //recursively call findParentOf for the rest of the path
      return it->findParentOf(local_name.substr(pos + 1));
    }
    // we are in the right child: check if a node or entry prefix matches
    const auto name_starts_with = [&](const auto& child) { return StringUtils::hasPrefix(child.name, local_name); };
    if (std::any_of(nodes.begin(), nodes.end(), name_starts_with) || std::any_of(entries.begin(), entries.end(), name_starts_with))
    {
      return this;
    }
    return nullptr;
  }

  Param::ParamEntry* Param::ParamNode::findEntryRecursive(const std::string& local_name)
  {
    ParamNode* parent = findParentOf(local_name);
    if (parent == nullptr)
    {
      return nullptr;
    }

    EntryIterator it = parent->findEntry(suffix(local_name));
    if (it == parent->entries.end())
    {
      return nullptr;
    }

    return &(*it);
  }

  void Param::ParamNode::insert(const ParamNode& node, const std::string& prefix)
  {
    std::string prefix2 = prefix + node.name;
    ParamNode* insert_node = descendCreating(this, prefix2);

    // check if the node exists as ParamEntry
    if (insert_node->findEntry(prefix2) != insert_node->entries.end())
    {
      std::string message = "Duplicate option \""
                            + prefix
                            + "\" into \""
                            + name
                            + "\", should not be added as ParamNode and ParamEntry at the same time (1).";
      throw Exception::InternalToolError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, message);
    }

    //check if the node already exists
    NodeIterator it = insert_node->findNode(prefix2);
    if (it != insert_node->nodes.end()) //append nodes and entries
    {
      for (const ParamNode& child : node.nodes)
      {
        it->insert(child);
      }
      for (const ParamEntry& entry : node.entries)
      {
        it->insert(entry);
      }
      if (it->description.empty() || !node.description.empty()) //replace description if not empty in new node
      {
        it->description = node.description;
      }
    }
    else //insert it
    {
      insert_node->nodes.push_back(node);
      insert_node->nodes.back().name = prefix2;
    }
  }

  void Param::ParamNode::insert(const ParamEntry& entry, const std::string& prefix)
  {
    std::string prefix2 = prefix + entry.name;
    ParamNode* insert_node = descendCreating(this, prefix2);

    // check if the entry exists as ParamNode
    if (insert_node->findNode(prefix2) != insert_node->nodes.end())
    {
      std::string message = "Duplicate option \""
                            + prefix
                            + "\" into \""
                            + name
                            + "\", should not be added as ParamNode and ParamEntry at the same time (2).";
      throw Exception::InternalToolError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, message);
    }

    //check if the entry already exists
    EntryIterator it = insert_node->findEntry(prefix2);
    if (it != insert_node->entries.end()) //overwrite entry
    {
      it->value = entry.value;
      it->tags = entry.tags;
      if (it->description.empty() || !entry.description.empty()) //replace description if not empty in new entry
      {
        it->description = entry.description;
      }
    }
    else //insert it
    {
      insert_node->entries.push_back(entry);
      insert_node->entries.back().name = prefix2;
    }
  }

  size_t Param::ParamNode::size() const
  {
    return std::accumulate(nodes.begin(), nodes.end(), entries.size(), [](size_t sum, const ParamNode& node) { return sum + node.size(); });
  }

  std::string Param::ParamNode::suffix(const std::string& key) const
  {
    size_t pos = key.rfind(':');
    if (pos != std::string::npos)
    {
      return StringUtils::substr(key, ++pos);
    }
    return key;
  }

  //********************************* Param **************************************

  Param::Param() :
    root_("ROOT", "")
  {
  }

  Param::~Param() = default;

  Param::Param(const ParamNode& node) :
    root_(node)
  {
    root_.name = "ROOT";
    root_.description = "";
  }

  bool Param::operator==(const Param& rhs) const
  {
    return root_ == rhs.root_;
  }

  void Param::setValue(const std::string& key, const ParamValue& value, const std::string& description, const std::vector<std::string>& tags)
  {
    root_.insert(ParamEntry("", value, description, tags), key);
  }

  void Param::setValidStrings(const std::string& key, const std::vector<std::string>& strings)
  {
    ParamEntry& entry = getEntry_(key);
    //check if correct parameter type
    if (!isStringType(entry.value.valueType()))
    {
      throw Exception::ElementNotFound(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, key);
    }
    //check for commas
    if (std::any_of(strings.begin(), strings.end(), [](const std::string& s) { return s.contains(','); }))
    {
      throw Exception::InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Comma characters in Param string restrictions are not allowed!");
    }
    entry.valid_strings = strings;
  }

  const std::vector<std::string>& Param::getValidStrings(const std::string& key) const
  {
    ParamEntry& entry = getEntry_(key);
    // check if correct parameter type
    if (!isStringType(entry.value.valueType()))
    {
      throw Exception::ElementNotFound(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, key);
    }
    return entry.valid_strings;
  }

  void Param::setMinInt(const std::string& key, int min)
  {
    ParamEntry& entry = getEntry_(key);
    if (!isIntType(entry.value.valueType()))
    {
      throw Exception::ElementNotFound(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, key);
    }
    entry.min_int = min;
  }

  void Param::setMaxInt(const std::string& key, int max)
  {
    ParamEntry& entry = getEntry_(key);
    if (!isIntType(entry.value.valueType()))
    {
      throw Exception::ElementNotFound(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, key);
    }
    entry.max_int = max;
  }

  void Param::setMinFloat(const std::string& key, double min)
  {
    ParamEntry& entry = getEntry_(key);
    if (!isDoubleType(entry.value.valueType()))
    {
      throw Exception::ElementNotFound(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, key);
    }
    entry.min_float = min;
  }

  void Param::setMaxFloat(const std::string& key, double max)
  {
    ParamEntry& entry = getEntry_(key);
    if (!isDoubleType(entry.value.valueType()))
    {
      throw Exception::ElementNotFound(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, key);
    }
    entry.max_float = max;
  }

  const ParamValue& Param::getValue(const std::string& key) const
  {
    return getEntry_(key).value;
  }

  const std::string& Param::getSectionDescription(const std::string& key) const
  {
    //This variable is used instead of "" as the method is used in
    //static initialization and thus cannot rely on "" been initialized.
    static std::string empty;

    ParamNode* node = root_.findParentOf(key);
    if (node == nullptr)
    {
      return empty;
    }

    Param::ParamNode::NodeIterator it = node->findNode(node->suffix(key));
    if (it == node->nodes.end())
    {
      return empty;
    }

    return it->description;
  }

  void Param::insert(const std::string& prefix, const Param& param)
  {
    if (&param == this)
    {
      // inserting into root_ while iterating over it would invalidate the iterators: insert a copy
      const Param copy(param);
      insert(prefix, copy);
      return;
    }
    for (const ParamNode& node : param.root_.nodes)
    {
      root_.insert(node, prefix);
    }
    for (const ParamEntry& entry : param.root_.entries)
    {
      root_.insert(entry, prefix);
    }
  }

  void Param::setDefaults(const Param& defaults, const std::string& prefix, bool showMessage)
  {
    const std::string prefix2 = sectionPrefix(prefix);

    std::string pathname;
    for (Param::ParamIterator it = defaults.begin(); it != defaults.end(); ++it)
    {
      const std::string name = prefix2 + it.getName();
      ParamEntry* existing = root_.findEntryRecursive(name);
      if (existing == nullptr)
      {
        if (showMessage)
          OPENMS_LOG_WARN << "Setting " << name << " to " << it->value << '\n';
        // the default's value, description, tags and restrictions in one insert (one path walk instead of one per
        // tag and restriction; restrictions of another value type are never set, so copying them changes nothing)
        ParamEntry entry(*it);
        entry.name.clear();
        root_.insert(entry, name);
      }
      else if (isStringType(existing->value.valueType()) && isStringType(it->value.valueType()))
      {
        // An existing string entry takes the defaults' string restrictions: the defaults
        // describe what the parameter is, checkDefaults() validates against them anyway,
        // and a Param built by hand (e.g. in pyOpenMS) otherwise keeps restrictions that
        // contradict them -- or none at all -- for good. Values are left untouched.
        existing->valid_strings = it->valid_strings;
      }

      //copy section descriptions
      for (const ParamIterator::TraceInfo& trace : it.getTrace())
      {
        if (trace.opened)
        {
          pathname += trace.name + ":";
        }
        else
        {
          pathname.resize(pathname.size() - trace.name.size() - 1);
        }
        std::string real_pathname = StringUtils::substr(pathname, 0, pathname.length() - 1); //remove ':' at the end
        if (!real_pathname.empty())
        {
          std::string description_old = getSectionDescription(prefix + real_pathname);
          const std::string& description_new = defaults.getSectionDescription(real_pathname);
          if (description_old.empty())
          {
            setSectionDescription(prefix2 + real_pathname, description_new);
          }
        }
      }
    }
  }

  void Param::remove(const std::string& key)
  {
    std::string keyname = key;
    if (StringUtils::hasSuffix(key, ':')) // delete section
    {
      keyname = StringUtils::substr(key, 0, key.length() - 1);

      ParamNode* node_parent = root_.findParentOf(keyname);
      if (node_parent != nullptr)
      {
        Param::ParamNode::NodeIterator it = node_parent->findNode(node_parent->suffix(keyname));
        if (it != node_parent->nodes.end())
        {
          std::string name = it->name;
          node_parent->nodes.erase(it); // will automatically delete subnodes
          if (node_parent->nodes.empty()  && node_parent->entries.empty())
          {
            // delete last section name (could be partial)
            remove(StringUtils::substr(keyname, 0, keyname.size() - name.size())); // keep last ':' to indicate deletion of a section
          }
        }
      }
    }
    else
    {
      ParamNode* node = root_.findParentOf(keyname);
      if (node != nullptr)
      {
        std::string entryname = node->suffix(keyname); // get everything beyond last ':'
        Param::ParamNode::EntryIterator it = node->findEntry(entryname);
        if (it != node->entries.end())
        {
          node->entries.erase(it); // delete entry
          if (node->nodes.empty()  && node->entries.empty())
          {
            // delete if section is now empty
            remove(StringUtils::substr(keyname, 0, keyname.length() - entryname.length())); // keep last ':' to indicate deletion of a section
          }
        }
      }
    }
  }

  void Param::removeAll(const std::string& prefix)
  {
    if (StringUtils::hasSuffix(prefix, ':'))//we have to delete one node only (and its subnodes)
    {
      const std::string section = StringUtils::substr(prefix, 0, prefix.length() - 1);
      ParamNode* node = root_.findParentOf(section);
      if (node != nullptr)
      {
        Param::ParamNode::NodeIterator it = node->findNode(node->suffix(section));
        if (it != node->nodes.end())
        {
          std::string name = it->name;
          node->nodes.erase(it); // will automatically delete subnodes
          if (node->nodes.empty()  && node->entries.empty())
          {
            // delete last section name (could be partial)
            removeAll(StringUtils::substr(prefix, 0, prefix.length() - name.length() - 1));// '-1' for the tailing ':'
          }
        }
      }
    }
    else //we have to delete all entries and nodes starting with the prefix
    {
      ParamNode* node = root_.findParentOf(prefix);
      if (node != nullptr)
      {
        std::string suffix = node->suffix(prefix); // name behind last ":"

        for (Param::ParamNode::NodeIterator it = node->nodes.begin(); it != node->nodes.end(); /*do nothing*/)
        {
          if (StringUtils::hasPrefix(it->name, suffix))
          {
            it = node->nodes.erase(it);
          }
          else
          {
            ++it;
          }
        }
        for (Param::ParamNode::EntryIterator it = node->entries.begin(); it != node->entries.end(); /*do nothing*/)
        {
          if (StringUtils::hasPrefix(it->name, suffix))
          {
            it = node->entries.erase(it);
          }
          else
          {
            ++it;
          }
        }
        // the parent node might now be empty (delete it as well - otherwise the trace might be broken)
        if (node->nodes.empty() && node->entries.empty())
        {
          // delete last section name (could be partial)
          removeAll(StringUtils::substr(prefix, 0, prefix.size() - suffix.size()));
        }
      }
    }
  }

  Param Param::copySubset(const Param& subset) const
  {
    ParamNode out("ROOT", "");

    for (const auto& entry : subset.root_.entries)
    {
      const auto& n = root_.findEntry(entry.name);
      if (n == root_.entries.end())
      {
        OPENMS_LOG_WARN << "Warning: Trying to copy non-existent parameter entry " << entry.name << std::endl;
      }
      else
      {
        out.insert(*n);
      }
    }

    for (const auto& node : subset.root_.nodes)
    {
      const auto& n = root_.findNode(node.name);
      if (n == root_.nodes.end())
      {
        OPENMS_LOG_WARN << "Warning: Trying to copy non-existent parameter node " << node.name << std::endl;
      }
      else
      {
        out.insert(*n);
      }
    }
    return Param(out);
  }

  Param Param::copy(const std::string& prefix, bool remove_prefix) const
  {
    ParamNode out("ROOT", "");

    ParamNode* node = root_.findParentOf(prefix);
    if (node == nullptr)
    {
      return Param();
    }
    //we have to copy this node only
    if (StringUtils::hasSuffix(prefix, ':'))
    {
      if (remove_prefix)
      {
        out = *node;
      }
      else
      {
        out.insert(*node, StringUtils::substr(prefix, 0, prefix.size() - node->name.size() - 1));
      }
    }
    else //we have to copy all entries and nodes starting with the right suffix
    {
      std::string suffix = node->suffix(prefix);
      for (Param::ParamNode::NodeIterator it = node->nodes.begin(); it != node->nodes.end(); ++it)
      {
        if (StringUtils::hasPrefix(it->name, suffix))
        {
          if (remove_prefix)
          {
            ParamNode tmp = *it;
            tmp.name = StringUtils::substr(tmp.name, suffix.size());
            out.insert(tmp);
          }
          else
          {
            out.insert(*it, StringUtils::substr(prefix, 0, prefix.size() - suffix.size()));
          }
        }
      }
      for (Param::ParamNode::EntryIterator it = node->entries.begin(); it != node->entries.end(); ++it)
      {
        if (StringUtils::hasPrefix(it->name, suffix))
        {
          if (remove_prefix)
          {
            ParamEntry tmp = *it;
            tmp.name = StringUtils::substr(tmp.name, suffix.size());
            out.insert(tmp);
          }
          else
          {
            out.insert(*it, StringUtils::substr(prefix, 0, prefix.size() - suffix.size()));
          }
        }
      }
    }

    return Param(out);
  }

  void Param::parseCommandLine(const int argc, const char** argv, const std::string& prefix)
  {
    const std::string prefix2 = sectionPrefix(prefix);

    //parse arguments
    std::string arg, arg1;
    for (int i = 1; i < argc; ++i)
    {
      //load the current and next argument:  arg and arg1 ("" at the last argument)
      arg = argv[i];
      arg1 = "";
      if (i + 1 < argc)
      {
        arg1 = argv[i + 1];
      }

      const bool arg_is_option = isOption(arg);
      const bool arg1_is_option = isOption(arg1);

      //flag (option without text argument)
      if (arg_is_option && arg1_is_option)
      {
        root_.insert(ParamEntry(arg, std::string(), ""), prefix2);
      }
      //option with argument
      else if (arg_is_option && !arg1_is_option)
      {
        root_.insert(ParamEntry(arg, arg1, ""), prefix2);
        ++i;
      }
      //just text arguments (not preceded by an option)
      else
      {
        appendToStringList(root_, prefix2 + "misc", arg);
      }
    }
  }

  void Param::parseCommandLine(const int argc, const char** argv, const std::map<std::string, std::string>& options_with_one_argument, const std::map<std::string, std::string>& options_without_argument, const std::map<std::string, std::string>& options_with_multiple_argument, const std::string& misc, const std::string& unknown)
  {
    //parse arguments
    std::string arg, arg1;
    for (int i = 1; i < argc; ++i)
    {
      //load the current and next argument:  arg and arg1 ("" at the last argument)
      arg = argv[i];
      arg1 = "";
      if (i + 1 < argc)
      {
        arg1 = argv[i + 1];
      }

      const bool arg_is_option = isOption(arg);
      const bool arg1_is_option = isOption(arg1);

      //with multiple argument
      if (options_with_multiple_argument.contains(arg))
      {
        //next argument is an option
        if (arg1_is_option)
        {
          root_.insert(ParamEntry("", std::vector<std::string>(), ""), options_with_multiple_argument.find(arg)->second);
        }
        //next argument is not an option
        else
        {
          std::vector<std::string> sl;
          int j = (i + 1);
          while (j < argc && !isOption(arg1))
          {
            sl.push_back(arg1);
            ++j;
            if (j < argc)
            {
              arg1 = argv[j];
            }
          }

          root_.insert(ParamEntry("", sl, ""), options_with_multiple_argument.find(arg)->second);
          i = j - 1;
        }
      }
      //without argument
      else if (options_without_argument.contains(arg))
      {
        root_.insert(ParamEntry("", "true", ""), options_without_argument.find(arg)->second);
      }
      //with one argument
      else if (options_with_one_argument.contains(arg))
      {
        //next argument is not an option
        if (!arg1_is_option)
        {
          root_.insert(ParamEntry("", arg1, ""), options_with_one_argument.find(arg)->second);
          ++i;
        }
        //next argument is an option
        else
        {
          root_.insert(ParamEntry("", std::string(), ""), options_with_one_argument.find(arg)->second);
        }
      }
      //unknown option
      else if (arg_is_option)
      {
        appendToStringList(root_, unknown, arg);
      }
      //just text argument
      else
      {
        appendToStringList(root_, misc, arg);
      }
    }
  }

  std::ostream& operator<<(std::ostream& os, const Param& param)
  {
    for (Param::ParamIterator it = param.begin(); it != param.end(); ++it)
    {
      os << '"';
      if (it.getName().length() > it->name.length() + 1)
      {
        os << it.getName().substr(0, it.getName().length() - it->name.length() - 1) << "|";
      }
      os  << it->name << "\" -> \"" << it->value << '"';
      if (!it->description.empty())
      {
        os << " (" << it->description << ")";
      }
      os << '\n';
    }
    return os;
  }

  size_t Param::size() const
  {
    return root_.size();
  }

  bool Param::empty() const
  {
    return size() == 0;
  }

  void Param::clear()
  {
    root_ = ParamNode("ROOT", "");
  }

  void Param::checkDefaults(const std::string& name, const Param& defaults, const std::string& prefix) const
  {
    //Extract right parameters
    const std::string prefix2 = sectionPrefix(prefix);
    Param check_values = copy(prefix2, true);

    //check
    for (ParamIterator it = check_values.begin(); it != check_values.end(); ++it)
    {
      //unknown parameter
      if (!defaults.exists(it.getName()))
      {
        OPENMS_LOG_WARN << "Warning: " << name << " received the unknown parameter '" << it.getName() << "'";
        if (!prefix2.empty())
        {
          OPENMS_LOG_WARN << " in '" << prefix2 << "'";
        }
        OPENMS_LOG_WARN << "!" << std::endl;
      }

      //different types
      ParamEntry* default_value = defaults.root_.findEntryRecursive(prefix2 + it.getName());
      if (default_value == nullptr)
      {
        continue;
      }
      if (default_value->value.valueType() != it->value.valueType())
      {
        const std::string d_type = typeName(default_value->value.valueType());
        const std::string p_type = typeName(it->value.valueType());
        throw Exception::InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, name + ": Wrong parameter type '" + p_type + "' for " + d_type + " parameter '" + it.getName() + "' given!");
      }
      //parameter restrictions
      ParamEntry pe = *default_value;
      pe.value = it->value;
      pe.name = it.getName(); // the full name (relative to prefix), for the message
      std::string s;
      if (!pe.isValid(s))
        throw Exception::InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, name + ": " + s);
    }
  }

  Param::ParamIterator Param::findFirst(const std::string& leaf) const
  {
    const std::string suffix = ":" + leaf;
    for (Param::ParamIterator it = this->begin(); it != this->end(); ++it)
    {
      if (StringUtils::hasSuffix(it.getName(), suffix))
      {
        return it;
      }
    }
    return this->end();
  }

  Param::ParamIterator Param::findNext(const std::string& leaf, const ParamIterator& start_leaf) const
  {
    // start at NEXT entry
    Param::ParamIterator it = start_leaf;
    if (it != this->end()) ++it;

    const std::string suffix = ":" + leaf;
    for (; it != this->end(); ++it)
    {
      if (StringUtils::hasSuffix(it.getName(), suffix))
      {
        return it;
      }
    }
    return this->end();
  }

  bool Param::update(const Param& p_outdated, const bool add_unknown)
  {
    return update(p_outdated, add_unknown, getGlobalLogWarn());
  }

  bool Param::update(const Param& p_outdated, const bool add_unknown, Logger::LogStream& stream)
  {
    bool fail_on_invalid_values = false;
    bool fail_on_unknown_parameters = false;
    return update(p_outdated, true, add_unknown, fail_on_invalid_values, fail_on_unknown_parameters, stream);
  }

  
  bool Param::update(const Param& p_outdated, bool verbose, const bool add_unknown, bool fail_on_invalid_values, bool fail_on_unknown_parameters, Logger::LogStream& stream)
  {
    bool is_update_success(true);
    // augment
    for (Param::ParamIterator it = p_outdated.begin(); it != p_outdated.end(); ++it)
    {
      Param::ParamEntry new_entry; // entry of new location (used to retain new description)
      std::string target_name; // fully qualified name in new param

      if (this->exists(it.getName()))
      {
        // param 'version': do not override!
        if (StringUtils::hasSuffix(it.getName(), ":version"))
        {
          if (this->getValue(it.getName()) != it->value)
          {
OPENMS_THREAD_CRITICAL(LOGSTREAM)
            stream << "Warning: for ':version' entry, augmented and Default Ini-File differ in value. Default value will not be altered!\n";
          }
          continue;
        }
        // param 'type': do not override!
        if (StringUtils::hasSuffix(it.getName(), ":type")) // only for TOPP type (e.g. PeakPicker:1:type), any other 'type' param is ok
        {
          size_t first = it.getName().find(':');
          if (first != std::string::npos &&
              it.getName().find(':', first+1) != std::string::npos)
          {
            if (this->getValue(it.getName()) != it->value) 
            {
                OPENMS_THREAD_CRITICAL(LOGSTREAM)
                stream << "Warning: for ':type' entry, augmented and Default Ini-File differ in value. Default value will not be altered!\n";
            }
            continue;
          }
        }

        // all other parameters:
        new_entry = this->getEntry(it.getName());
        target_name = it.getName();

      }
      else // outdated param non-existent in new param
      {
        // search by suffix in new param. Only match complete names, e.g. myname will match newsection:myname, but not newsection:othermyname
        Param::ParamEntry l1_entry = p_outdated.getEntry(it.getName());
        // since the outdated param with full path does not exist within new param,
        // we will never find the new entry by using exists() as above, thus
        // its safe to modify it here

        ParamIterator it_match = this->findFirst(l1_entry.name);
        if (it_match != this->end())
        {
          // make sure the same leaf name does not exist at any other position
          if (this->findNext(l1_entry.name, it_match) == this->end())
          {
OPENMS_THREAD_CRITICAL(LOGSTREAM)
            stream << "Found '" << it.getName() << "' as '" << it_match.getName() << "' in new param.\n";
            new_entry = this->getEntry(it_match.getName());
            target_name = it_match.getName();
          }
        }

        if (target_name.empty()) // no mapping was found
        {
          if (fail_on_unknown_parameters)
          {
OPENMS_THREAD_CRITICAL(LOGSTREAM)
            stream << "Unknown (or deprecated) Parameter '" << it.getName() << "' given in outdated parameter file!\n";
            is_update_success = false;
          }
          else if (add_unknown)
          {
OPENMS_THREAD_CRITICAL(LOGSTREAM)
            stream << "Unknown (or deprecated) Parameter '" << it.getName() << "' given in outdated parameter file! Adding to current set.\n";
            this->root_.insert(p_outdated.getEntry(it.getName()), parentPrefix(it.getName()));
          }
          else if (verbose)
          {
OPENMS_THREAD_CRITICAL(LOGSTREAM)
            stream << "Unknown (or deprecated) Parameter '" << it.getName() << "' given in outdated parameter file! Ignoring parameter. \n";
          }
          continue;
        }
      }

      // do the actual updating (we found a matching pair)
      if (new_entry.value.valueType() == it->value.valueType())
      {
        if (new_entry.value != it->value)
        {
          // check entry for consistency (in case restrictions have changed)
          ParamValue default_value = new_entry.value;
          new_entry.value = it->value;
          // the message names the parameter by its full name in this Param (e.g. 'section:name', as a tool's user
          // sets it), not by its leaf name alone, which several sections may share
          new_entry.name = target_name;
          std::string validation_result;
          if (new_entry.isValid(validation_result))
          {
            // overwrite default value
            if (verbose) 
            {
OPENMS_THREAD_CRITICAL(LOGSTREAM)
                stream << "Default-Parameter '" << target_name << "' overridden: '" << default_value << "' --> '" << it->value << "'!\n";
            }
            this->setValue(target_name, it->value, new_entry.description, this->getTags(target_name));
          }
          else
          {
OPENMS_THREAD_CRITICAL(LOGSTREAM)
            stream << validation_result;
            if (fail_on_invalid_values)
            {
OPENMS_THREAD_CRITICAL(LOGSTREAM)
              stream << " Updating failed!\n";
              is_update_success = false;
            }
            else
            {
OPENMS_THREAD_CRITICAL(LOGSTREAM)
              stream << " Ignoring invalid value (using new default '" << default_value << "')!\n";
              new_entry.value = default_value;
            }
          }
        }
        // else: value stayed the same .. nothing to be done
      }
      else
      {
OPENMS_THREAD_CRITICAL(LOGSTREAM)
        stream << "Parameter '" << it.getName() << "' has changed value type!\n";
        if (fail_on_invalid_values)
        {
OPENMS_THREAD_CRITICAL(LOGSTREAM)
          stream << " Updating failed!\n";
          is_update_success = false;
        } 
        else
        {
OPENMS_THREAD_CRITICAL(LOGSTREAM)
          stream << " Ignoring invalid value (using new default)!\n";
        }
      }

    } // next param in outdated tree

    return is_update_success;
  }

  void Param::merge(const OpenMS::Param& toMerge)
  {
    // keep track of the path inside the param tree
    std::string pathname;

    // augment
    for (Param::ParamIterator it = toMerge.begin(); it != toMerge.end(); ++it)
    {
      const std::string prefix = parentPrefix(it.getName());

      // we care only about values that do not exist already
      if (!this->exists(it.getName()))
      {
        OPENMS_LOG_DEBUG << "[Param::merge] merging " << it.getName() << '\n';
        this->root_.insert(*it, prefix);
      }

      //copy section descriptions
      const std::vector<ParamIterator::TraceInfo>& trace = it.getTrace();
      for (std::vector<ParamIterator::TraceInfo>::const_iterator traceIt = trace.begin(); traceIt != trace.end(); ++traceIt)
      {
        if (traceIt->opened)
        {
          OPENMS_LOG_DEBUG << "[Param::merge] extending param trace " << traceIt->name << " (" << pathname << ")\n";
          pathname += traceIt->name + ":";
        }
        else
        {
          OPENMS_LOG_DEBUG << "[Param::merge] reducing param trace " << traceIt->name << " (" << pathname << ")\n";
          if (StringUtils::hasSuffix(pathname, traceIt->name + ":"))
            pathname.resize(pathname.size() - traceIt->name.size() - 1);
        }
        std::string real_pathname = StringUtils::substr(pathname, 0, pathname.size() - 1);//remove ':' at the end
        if (!real_pathname.empty())
        {
          std::string description_old = getSectionDescription(prefix + real_pathname);
          const std::string& description_new = toMerge.getSectionDescription(real_pathname);
          if (description_old.empty())
          {
            setSectionDescription(real_pathname, description_new);
          }
        }
      }

    }
  }

  void Param::updateExisting(const Param& source)
  {
    for (Param::ParamIterator it = begin(); it != end(); ++it)
    {
      const std::string name = it.getName();
      if (source.exists(name))
      {
        // only the value: this param's description, tags and restrictions stay
        getEntry_(name).value = source.getValue(name);
      }
    }
  }

  void Param::setSectionDescription(const std::string& key, const std::string& description)
  {
    ParamNode* node = root_.findParentOf(key);
    if (node == nullptr)
    {
      throw Exception::ElementNotFound(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, key);
    }

    Param::ParamNode::NodeIterator it = node->findNode(node->suffix(key));
    if (it == node->nodes.end())
    {
      throw Exception::ElementNotFound(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, key);
    }
    it->description = description;
  }

  void Param::addSection(const std::string& key, const std::string& description)
  {
    root_.insert(ParamNode("",description),key);
  }

  Param::ParamIterator Param::begin() const
  {
    return ParamIterator(root_);
  }

  Param::ParamIterator Param::end() const
  {
    return ParamIterator();
  }

  Param::ParamIterator::ParamIterator() :
    root_(nullptr),
    current_(0),
    stack_(),
    trace_()
  {
  }

  Param::ParamIterator::ParamIterator(const Param::ParamNode& root) :
    root_(&root),
    current_(-1),
    stack_(),
    trace_()
  {
    //Empty Param => begin == end iterator
    if (root_->entries.empty() && root_->nodes.empty())
    {
      root_ = nullptr;
      return;
    }

    //find first entry
    stack_.push_back(root_);
    operator++();
  }

  Param::ParamIterator::~ParamIterator() = default;

  const Param::ParamEntry& Param::ParamIterator::operator*()
  {
    return stack_.back()->entries[current_];
  }

  const Param::ParamEntry* Param::ParamIterator::operator->()
  {
    return &(stack_.back()->entries[current_]);
  }

  Param::ParamIterator Param::ParamIterator::operator++(int)
  {
    ParamIterator tmp(*this);
    ++(*this);
    return tmp;
  }

  Param::ParamIterator& Param::ParamIterator::operator++()
  {
    if (root_ == nullptr)
    {
      return *this;
    }
    trace_.clear();
    while (true)
    {
      const Param::ParamNode* node = stack_.back();


      //check if there is a next entry in the current node
      if (current_ + 1 < (int)node->entries.size())
      {
        ++current_;
        return *this;
      }
      //visit subnodes after entries
      else if (!node->nodes.empty())
      {
        current_ = -1;
        stack_.push_back(&(node->nodes[0]));
        //track changes (enter a node)
        trace_.emplace_back(node->nodes[0].name, node->nodes[0].description, true);

        continue;
      }
      //go back in tree until the node we came from is not the last subnode
      //of the current node. Go into the next subnode.
      else
      {
        while (true)
        {
          const Param::ParamNode* last = node;
          stack_.pop_back();
          //we have reached the end
          if (stack_.empty())
          {
            root_ = nullptr;
            return *this;
          }
          node = stack_.back();

          //track changes (leave a node)
          if (!trace_.empty() && trace_.back().name == last->name && trace_.back().opened) // was empty subnode
          {
            trace_.pop_back();
          }
          else
          {
            trace_.emplace_back(last->name, last->description, false);
          }

          //check of new subtree is accessible
          unsigned int next_index = (last - &(node->nodes[0])) + 1;
          if (next_index < node->nodes.size())
          {
            current_ = -1;
            stack_.push_back(&(node->nodes[next_index]));
            //track changes (enter a node)
            trace_.emplace_back(node->nodes[next_index].name, node->nodes[next_index].description, true);
            break;
          }
        }
      }
    }
  }

  bool Param::ParamIterator::operator==(const ParamIterator& rhs) const
  {
    return (root_ == nullptr && rhs.root_ == nullptr) || (stack_ == rhs.stack_ && current_ == rhs.current_);
  }

  bool Param::ParamIterator::operator!=(const ParamIterator& rhs) const
  {
    return !operator==(rhs);
  }

  std::string Param::ParamIterator::getName() const
  {
    std::string tmp;
    for (std::vector<const Param::ParamNode*>::const_iterator it = stack_.begin() + 1; it != stack_.end(); ++it)
    {
      tmp += (*it)->name + ':';
    }
    return tmp + stack_.back()->entries[current_].name;
  }

  const std::vector<Param::ParamIterator::TraceInfo>& Param::ParamIterator::getTrace() const
  {
    return trace_;
  }

  const Param::ParamEntry& Param::getEntry(const std::string& key) const
  {
    return getEntry_(key);
  }

  ParamValue::ValueType Param::getValueType(const std::string& key) const
  {
    return getEntry_(key).value.valueType();
  }

  const std::string& Param::getDescription(const std::string& key) const
  {
    return getEntry_(key).description;
  }

  void Param::addTag(const std::string& key, const std::string& tag)
  {
    if (tag.contains(','))
    {
      throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Param tags may not contain comma characters", tag);
    }
    getEntry_(key).tags.insert(tag);
  }

  void Param::addTags(const std::string& key, const std::vector<std::string>& tags)
  {
    ParamEntry& entry = getEntry_(key);
    for (const std::string& tag : tags)
    {
      if (tag.contains(','))
      {
        throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Param tags may not contain comma characters", tag);
      }
      entry.tags.insert(tag);
    }
  }

  std::vector<std::string> Param::getTags(const std::string& key) const
  {
    const ParamEntry& entry = getEntry_(key);
    return std::vector<std::string>(entry.tags.begin(), entry.tags.end());
  }

  void Param::clearTags(const std::string& key)
  {
    getEntry_(key).tags.clear();
  }

  bool Param::hasTag(const std::string& key, const std::string& tag) const
  {
    return getEntry_(key).tags.count(tag);
  }

  bool Param::exists(const std::string& key) const
  {
    return root_.findEntryRecursive(key);
  }

  bool Param::hasSection(const std::string &key) const
  {
    // a trailing colon is optional
    const std::string section = StringUtils::hasSuffix(key, ':') ? key.substr(0, key.size() - 1) : key;
    return root_.findParentOf(section) != nullptr;
  }

  Param::ParamEntry& Param::getEntry_(const std::string& key) const
  {
    ParamEntry* entry = root_.findEntryRecursive(key);
    if (entry == nullptr)
    {
      throw Exception::ElementNotFound(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, key);
    }

    return *entry;
  }

} //namespace
