def set_config_value(text, name, value):
    lines = text.splitlines()
    updated = False

    for index, line in enumerate(lines):
        content, separator, comment = line.partition("#")

        if "=" not in content:
            continue

        key, _ = content.split("=", maxsplit=1)

        if key.strip() == name:
            suffix = f"  #{comment}" if separator else ""
            lines[index] = f"{key}={value}{suffix}"
            updated = True
            break

    if not updated:
        lines.append(f"{name}={value}")

    return "\n".join(lines) + "\n"
