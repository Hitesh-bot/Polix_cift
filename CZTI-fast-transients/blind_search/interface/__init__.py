# /home/sandesh/Desktop/flask/CZTI-fast-transients/sandesh/__init__.py
# from flask import Flask
import os
import sys
from .utility_manager import UtilityManager
from .database import AuthDatabaseManager
from .database import EventDatabaseManager
from .auth import auth
from .admin import admin_bp
from .generate_gcn import GCNGenerator
from .inspect import inspect_bp

# Add the parent directory to Python path to import T90
sys.path.append(os.path.join(os.path.dirname(__file__), '..'))
from T90 import T90

import logging

# logging.basicConfig(
#     filename='app.log',  # Log file name
#     level=logging.INFO,  # Or DEBUG, ERROR etc.
#     format='%(asctime)s - %(levelname)s - %(message)s'
# )




__all__ = ["UtilityManager", "A","", "auth", "admin_bp","inspect_bp"]
























