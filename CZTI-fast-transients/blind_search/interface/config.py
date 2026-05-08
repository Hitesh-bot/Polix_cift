import os
import yaml

def load_config_yaml():
    """Load configuration from config.yaml file"""
    # Look for config.yaml in the blind_search directory
    current_dir = os.path.dirname(os.path.abspath(__file__))
    config_yaml_path = os.path.join(os.path.dirname(current_dir), 'config.yaml')
    
    try:
        with open(config_yaml_path, 'r') as file:
            return yaml.safe_load(file)
    except FileNotFoundError:
        print(f"Warning: config.yaml not found at {config_yaml_path}")
        return {}
    except Exception as e:
        print(f"Error loading config.yaml: {e}")
        return {}

def resolve_path(path_from_yaml, base_directory):
    """Resolve path - if it's relative, make it relative to base_directory, otherwise use as absolute"""
    if path_from_yaml and not os.path.isabs(path_from_yaml):
        # It's a relative path, make it relative to base_directory
        return os.path.join(base_directory, path_from_yaml)
    else:
        # It's already an absolute path, use as-is
        return path_from_yaml

# Load configuration from YAML
config = load_config_yaml()

# Base directory for fallback paths (current interface directory)
# base_dir = os.path.dirname(os.path.abspath(__file__))

# Fetch ALL interface-specific paths from YAML
base_dir = config.get('base_dir', os.path.dirname(os.path.abspath(__file__)))
event_db_path = config.get('event_db_path', os.path.join(base_dir, "data", "04_06_data_base"))
auth_db_path = config.get('auth_db_path', os.path.join(base_dir, "login_reg_database"))
external_coinsidence_database_path = config.get('external_coinsidence_database_path', os.path.join(base_dir, 'data', '02_06_triggered_searches_copy.db'))
data_products_path = config.get('data_products_path', os.path.join(base_dir, "data", "local_level2"))
external_triggers_products_path = config.get('external_triggers_products_path', os.path.join(data_products_path, 'external_triggers'))
orbit_info_path = config.get('orbit_info_path', os.path.join(base_dir, "data", "orbitinfo.csv"))
ip_address = config.get('IP_address')
port = config.get('port')

print(f"Configuration loaded from {os.path.join(base_dir, 'config.yaml')}")
print(f"Event DB Path: {event_db_path}")
print(f"Auth DB Path: {auth_db_path}")
print(f"External Coinsidence Database Path: {external_coinsidence_database_path}")
print(f"Data Products Path: {data_products_path}")
print(f"External Triggers Products Path: {external_triggers_products_path}")
print(f"Orbit Info Path: {orbit_info_path}")